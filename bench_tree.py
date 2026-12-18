"""Tree simulation with inherited site IDs and reference projection controls."""

import itertools
import math
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from bench_suite import fasta, table
from Bio import Phylo
from Bio.Phylo.BaseTree import Clade, Tree
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
from Bio.Seq import reverse_complement


def simulate(seed, height, count, scale=1, lowcomp=True, archive=None):
    birth, mut, repeat, transform = map(
        np.random.default_rng, np.random.SeedSequence(seed).spawn(4)
    )
    root = Clade(branch_length=0)
    active = [root]
    while True:
        dt = birth.exponential(1 / len(active))
        for tip in active:
            tip.branch_length += dt
        if len(active) == count:
            break
        tip = active.pop(birth.integers(len(active)))
        tip.clades = [Clade(branch_length=0), Clade(branch_length=0)]
        active.extend(tip.clades)
    tree = Tree(root=root)
    depth = tree.distance(active[0])
    for node in tree.find_clades():
        node.branch_length *= height / depth
    for i, node in enumerate(active):
        node.name = f"sp{i:02d}"
    sizes = np.array([85000, 25000, 18000]) // scale
    labels = np.repeat(np.arange(3), sizes)
    data = {}

    def record(node, kind, pos, sites):
        if archive:
            table(
                archive / "history.tsv",
                "descendants type offset site_ids",
                [
                    ",".join(sorted(t.name for t in node.get_terminals())),
                    kind,
                    pos,
                    ",".join(map(str, sites + 1)),
                ],
            )

    def insert(ids, seq, pos, bases):
        nonlocal labels
        new = np.arange(len(labels), len(labels) + len(bases))
        labels = np.append(labels, np.full(len(bases), labels[ids[pos]]))
        return np.insert(ids, pos, new), np.insert(seq, pos, bases)

    def visit(node, ids, seq):
        t = node.branch_length
        seq = seq.copy()
        idx = np.flatnonzero(mut.random(len(seq)) < -0.75 * np.expm1(-4 * t / 3))
        seq[idx] = (seq[idx] + mut.integers(1, 4, len(idx))) % 4
        for _ in range(mut.poisson(len(seq) * 0.075 * t)):
            pos = mut.integers(len(seq))
            n = min(50, mut.geometric(0.35))
            if mut.random() < 0.5:
                ids, seq = insert(ids, seq, pos, mut.integers(0, 4, n))
                record(node, "I", pos, ids[pos : pos + n])
            else:
                record(node, "D", pos, ids[pos : pos + n])
                ids, seq = (
                    np.delete(ids, slice(pos, pos + n)),
                    np.delete(seq, slice(pos, pos + n)),
                )
        if node.clades:
            for child in node.clades:
                visit(child, ids, seq)
            return
        if lowcomp:
            for i in range(10):
                bases = (
                    np.tile(
                        repeat.integers(0, 4, repeat.integers(2, 7)),
                        repeat.integers(5, 21),
                    )
                    if i < 6
                    else np.full(repeat.integers(10, 51), repeat.choice([0, 3]))
                )
                pos = repeat.integers(len(seq))
                ids, seq = insert(ids, seq, pos, bases)
                record(
                    node, "SSR" if i < 6 else "poly", pos, ids[pos : pos + len(bases)]
                )
        ir = labels[ids] == 1
        # Negative IDs encode the mirrored copy. Offset by one so ID zero remains distinct.
        ids = np.r_[ids + 1, -(ids[ir][::-1] + 1)]
        raw = (
            np.frombuffer(b"ACGT", dtype="S1")[np.r_[seq, 3 - seq[ir][::-1]]]
            .tobytes()
            .decode()
        )
        data[node.name] = (raw, ids, int(transform.integers(len(raw))))

    visit(root, np.arange(len(labels)), mut.integers(0, 4, len(labels)))
    return tree, dict(sorted(data.items())), labels


def representation(seq, ids, k, mode):
    shift = k if mode in ("rot", "both") else 0
    s = seq[shift:] + seq[:shift]
    order = np.roll(ids, -shift)
    if mode in ("rc", "both"):
        s = reverse_complement(s)
        order = order[::-1]
    return s, order


def rf(a, b):
    def names(tree):
        return [x.name for x in tree.get_terminals()]

    all_names = set(names(a))
    if (
        set(names(b)) != all_names
        or len(names(a)) != len(names(b))
        or len(all_names) != len(names(a))
    ):
        raise ValueError("inconsistent or duplicate taxa")

    def splits(tree):
        result = set()
        for node in tree.get_nonterminals():
            left = {t.name for t in node.get_terminals()}
            if 1 < len(left) < len(all_names) - 1:
                result.add(min(tuple(sorted(left)), tuple(sorted(all_names - left))))
        return result

    return len(splits(a) ^ splits(b)) / (2 * (len(all_names) - 3))


def distance(x, y):
    a, b = [np.frombuffer(s.encode(), dtype="S1") for s in (x, y)]
    bases = np.frombuffer(b"ACGT", dtype="S1")
    mask = np.isin(a, bases) & np.isin(b, bases)
    n = int(mask.sum())
    p = float(np.mean(a[mask] != b[mask])) if n else None
    return n, p, -0.75 * math.log1p(-4 * p / 3) if n and p < 0.75 else None


def matrices(rows):
    return {
        (i, j): distance(rows[i], rows[j])
        for i, j in itertools.combinations(sorted(rows), 2)
    }


def infer(names, matrix):
    if any(v[2] is None for v in matrix.values()):
        return None
    dm = DistanceMatrix(
        names,
        [[matrix[a, b][2] for a in names[:i]] + [0.0] for i, b in enumerate(names)],
    )
    return DistanceTreeConstructor().nj(dm)


def experiment(run, seed, height):
    args = run.args
    label = f"s{seed}_h{height}"
    folder = run.out / label
    folder.mkdir()
    tree, data, labels = simulate(
        seed, height, args.taxa, 16 if args.quick else 1, not args.no_repeats, folder
    )
    Phylo.write(tree, folder / "truth.nwk", "newick", format_branch_length="%.12f")
    names = list(data)
    np.savez_compressed(
        folder / "sites.npz", labels=labels, **{i: v[1] for i, v in data.items()}
    )
    fasta(folder / "raw.fa", {i: v[0] for i, v in data.items()})
    ids = np.unique(np.concatenate([v[1] for v in data.values()]))
    truth = {}
    for name, (s, x, k) in data.items():
        if len(x) != len(s) or len(np.unique(x)) != len(x):
            raise ValueError("non-unique site IDs")
        row = np.full(len(ids), b"-", dtype="S1")
        row[np.searchsorted(ids, x)] = np.frombuffer(s.encode(), dtype="S1")
        truth[name] = row.tobytes().decode()
        table(run.out / "shifts.tsv", "tree leaf shift", [label, name, k])
    t = matrices(truth)

    def save(key, dm):
        for (i, j), (n, p, d) in dm.items():
            table(
                run.out / "distances.tsv",
                "tree method a b sites p jc truth_jc path",
                [label, key, i, j, n, p, d, t[i, j][2], tree.distance(i, j)],
            )
        nj = infer(names, dm)
        if nj:
            Phylo.write(nj, folder / f"{key}.nwk", "newick")
        x, y = (
            np.array(
                [
                    (t[k][2], v[2])
                    for k, v in dm.items()
                    if v[2] is not None and t[k][2] is not None
                ]
            )
            .reshape(-1, 2)
            .T
        )
        table(
            run.out / "trees.tsv",
            "tree method valid_pairs rf bias mae slope pearson",
            [
                label,
                key,
                len(x),
                rf(tree, nj) if nj else None,
                np.mean(y - x) if len(x) else None,
                np.mean(abs(y - x)) if len(x) else None,
                np.polyfit(x, y, 1)[0] if len(x) > 1 and np.ptp(x) else None,
                np.corrcoef(x, y)[0, 1]
                if len(x) > 1 and np.ptp(x) and np.ptp(y)
                else None,
            ],
        )

    save("T", t)
    avg = {i: np.mean([v[2] for pair, v in t.items() if i in pair]) for i in names}
    refs = list(dict.fromkeys([names[0], min(avg, key=avg.get), max(avg, key=avg.get)]))
    for r in refs:
        keep = np.frombuffer(truth[r].encode(), dtype="S1") != b"-"
        projected = {
            i: np.frombuffer(s.encode(), dtype="S1")[keep].tobytes().decode()
            for i, s in truth.items()
        }
        save("P_" + r, matrices(projected))
        shared = sum(
            (np.frombuffer(s.encode(), dtype="S1") != b"-").astype(int)
            for s in truth.values()
        )
        table(
            run.out / "lost.tsv",
            "tree ref shared_lost",
            [label, r, int(sum((shared >= 2) & ~keep))],
        )
    for mode in ["raw", "rot", "rc", "both"]:
        inputs = {
            i: representation(*data[i], mode if i != names[0] else "raw") for i in names
        }
        for i, (s, x) in inputs.items():
            original, sites, shift = data[i]
            if i != names[0] and mode in ("rc", "both"):
                s, x = reverse_complement(s), x[::-1]
            if i != names[0] and mode in ("rot", "both"):
                s, x = s[-shift:] + s[:-shift], np.roll(x, shift)
            if s != original or not np.array_equal(x, sites):
                raise ValueError("irreversible transform")
        paths = {
            i: fasta(folder / f"{mode}.{i}.fa", {i: s}) for i, (s, _) in inputs.items()
        }
        todo = (
            list(itertools.combinations(names, 2))
            if mode == "raw"
            else [(names[0], j) for j in names[1:]]
        )
        selected = refs if mode == "raw" else names[:1]
        todo.extend((i, j) for i in selected for j in names if j < i)
        rows = {i: {i: inputs[i][0]} for i in selected}

        def align(pair, mode=mode, paths=paths, inputs=inputs):
            i, j = pair
            result = run.pair(f"{label}.{mode}.{i}.{j}", paths[i], paths[j])
            if result is None:
                return None, None
            parsed, proj = result
            s, x = inputs[i]
            _, y = inputs[j]
            sign = "-" if mode in ("rc", "both") else "+"
            tp = sum(
                x[r] == y[q] and st == sign for _, _, r, st, q in parsed["aligned"]
            )
            expected = len(np.intersect1d(x, y, assume_unique=True))
            table(
                run.out / "pairs.tsv",
                "tree mode ref qry tp pred truth f1",
                [
                    label,
                    mode,
                    i,
                    j,
                    tp,
                    len(parsed["aligned"]),
                    expected,
                    2 * tp / (expected + len(parsed["aligned"])),
                ],
            )
            return distance(s, proj[i]), proj[i]

        direct = {}
        with ThreadPoolExecutor(args.jobs) as pool:
            for (i, j), (d, row) in zip(todo, pool.map(align, todo)):
                if i < j:
                    direct[i, j] = d or (0, None, None)
                if i in rows and row is not None:
                    rows[i][j] = row
        if mode == "raw":
            save("D", direct)
        for r, msa in rows.items():
            if len(msa) != len(names):
                continue
            key = f"W_{mode}_{r}"
            fasta(folder / f"{key}.fa", msa)
            save(key, matrices(msa))
    unique = {i: s[: int((x > 0).sum())] for i, (s, x, k) in data.items()}
    # Use the same unprojected one-IR input and truth for both tools.
    single = {i: s[int((ids < 0).sum()) :] for i, s in truth.items()}
    t = matrices(single)
    save("T_single", t)

    def project(msa):
        mask = np.frombuffer(msa[names[0]].encode(), dtype="S1") != b"-"
        return matrices(
            {
                i: np.frombuffer(s.encode(), dtype="S1")[mask].tobytes().decode()
                for i, s in msa.items()
            }
        )

    save("P_single", project(single))
    paths = {i: fasta(folder / f"single.{i}.fa", {i: s}) for i, s in unique.items()}
    ref = names[0]

    def linear(q):
        result = run.pair(f"{label}.single.{ref}.{q}", paths[ref], paths[q], False)
        return result[1][ref] if result else None

    with ThreadPoolExecutor(args.jobs) as pool:
        rows = {ref: unique[ref], **dict(zip(names[1:], pool.map(linear, names[1:])))}
    if None not in rows.values():
        fasta(folder / "W_single.fa", rows)
        save("W_single", matrices(rows))
    mafft = run.mafft(label + ".mafft", unique)
    if mafft:
        save("MAFFT_single", matrices(mafft))
        save("MAFFT_projected", project(mafft))
