"""Tree simulation with inherited site IDs and reference projection controls."""

import itertools
import json
import math
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from bench_suite import digest, fasta, table
from Bio import Phylo
from Bio.Phylo.BaseTree import Clade, Tree
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
from Bio.Seq import reverse_complement
from wga_star import select_reference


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


def _split_differences(a, b):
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

    left, right = splits(a), splits(b)
    return left - right, right - left


def rf(a, b):
    missing, extra = _split_differences(a, b)
    return (len(missing) + len(extra)) / (2 * (a.count_terminals() - 3))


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


def validate_pair_matrix(matrix, names, label="distance matrix"):
    """Require exactly one value for every expected unordered taxon pair."""
    names = sorted(names)
    if len(names) != len(set(names)):
        raise ValueError(f"{label}: duplicate taxon IDs")
    expected = set(itertools.combinations(names, 2))
    observed = set(matrix)
    if observed != expected:
        missing = sorted(expected - observed)
        extra = sorted(observed - expected)
        raise ValueError(
            f"{label}: incomplete pair matrix; missing={missing[:5]}, extra={extra[:5]}"
        )
    return expected


def score_projected_pairs(site_ids, mapped_ids, forward, *, truth_matrix=None):
    """Score all projected unordered leaf pairs from site IDs and strand.

    ``mapped_ids[leaf]`` is the signed homolog ID at each reference column;
    zero denotes no mapped base. ``forward`` records the orientation relative
    to the reference for each projected column. The return rows are
    ``(leaf_a, leaf_b, tp, pred, truth, f1)``.
    For simulated ACGT-only leaves the valid-column counts in T are exactly
    the homolog intersections, independent of the chosen reference.
    """
    names = sorted(site_ids)
    if set(mapped_ids) != set(names) or set(forward) != set(names):
        raise ValueError("projected rows do not match truth taxa")
    lengths = set()
    normalized = {}
    orientations = {}
    for name in names:
        truth = np.asarray(site_ids[name])
        mapped = np.asarray(mapped_ids[name])
        strand = np.asarray(forward[name], dtype=bool)
        if truth.ndim != 1 or np.any(truth == 0) or len(np.unique(truth)) != len(truth):
            raise ValueError(f"{name}: invalid or duplicate truth site IDs")
        if mapped.ndim != 1 or strand.ndim != 1 or len(mapped) != len(strand):
            raise ValueError(f"{name}: invalid projected site/orientation rows")
        lengths.add(len(mapped))
        normalized[name] = mapped
        orientations[name] = strand
    if len(lengths) != 1:
        raise ValueError("projected leaves do not share one reference coordinate axis")

    rows = []
    for a, b in itertools.combinations(names, 2):
        aid, bid = normalized[a], normalized[b]
        both = (aid != 0) & (bid != 0)
        predicted = int(both.sum())
        truth = (truth_matrix[a, b][0] if truth_matrix is not None else
                 int(np.intersect1d(site_ids[a], site_ids[b], assume_unique=True).size))
        tp = int(
            (both & (aid == bid) & (orientations[a] == orientations[b])).sum()
        )
        denominator = predicted + truth
        f1 = 2 * tp / denominator if denominator else None
        rows.append((a, b, tp, predicted, truth, f1))
    return rows


def expected_alignment_strand(mode, reference, query, fixed_anchor):
    """Expected strand after the benchmark reverse-complement transforms."""
    if mode not in ("raw", "rot", "rc", "both"):
        raise ValueError(f"unknown transform mode: {mode}")
    reverse_modes = mode in ("rc", "both")
    ref_reversed = reverse_modes and reference != fixed_anchor
    query_reversed = reverse_modes and query != fixed_anchor
    return "-" if ref_reversed != query_reversed else "+"


def infer(names, matrix):
    if any(v[2] is None for v in matrix.values()):
        return None
    dm = DistanceMatrix(
        names,
        [[matrix[a, b][2] for a in names[:i]] + [0.0] for i, b in enumerate(names)],
    )
    return DistanceTreeConstructor().nj(dm)


def generate_tree(args, seed, height, folder, truth_dir):
    folder.mkdir()
    if truth_dir != folder:
        truth_dir.mkdir(parents=True)
    tree, data, labels = simulate(
        seed, height, args.taxa, 16 if args.quick else 1, not args.no_repeats, truth_dir
    )
    Phylo.write(tree, truth_dir / "truth.nwk", "newick", format_branch_length="%.12f")
    np.savez_compressed(
        truth_dir / "sites.npz", labels=labels, **{i: v[1] for i, v in data.items()}
    )
    fasta(folder / "raw.fa", {i: v[0] for i, v in data.items()})
    shifts = folder.parent if truth_dir == folder else truth_dir
    for name, (_, _, k) in data.items():
        table(shifts / "shifts.tsv", "tree leaf shift", [folder.name, name, k])
    return tree, data


class TreeScores:
    """One truth alignment and the reference-specific projections derived from it."""

    def __init__(self, out, folder, tree, sequences, sites, version=None):
        self.out, self.folder, self.tree = out, folder, tree
        self.sites, self.version = sites, version
        self.names = sorted(sequences)
        ids = np.unique(np.concatenate(list(sites.values())))
        # Mirrored IR copies have negative IDs and sort before every original site.
        self._single_start = int(np.searchsorted(ids, 0))
        self.truth = {}
        shared = np.zeros(len(ids), dtype=np.int32)
        for name, s in sequences.items():
            x = sites[name]
            if len(x) != len(s) or len(np.unique(x)) != len(x):
                raise ValueError("non-unique site IDs")
            row = np.full(len(ids), b"-", dtype="S1")
            columns = np.searchsorted(ids, x)
            row[columns] = np.frombuffer(s.encode(), dtype="S1")
            shared[columns] += 1
            self.truth[name] = row.tobytes().decode()
        self.shared = shared >= 2
        self.t = matrices(self.truth)
        self.save("T", self.t, self.t)

    def single_copy_truth(self):
        return {name: row[self._single_start:] for name, row in self.truth.items()}

    def save(self, key, dm, truth_dm):
        names, tree, folder = self.names, self.tree, self.folder
        label = folder.name
        validate_pair_matrix(dm, names, key)
        validate_pair_matrix(truth_dm, names, f"{key} truth")
        for (i, j), (n, p, d) in dm.items():
            table(
                self.out / "distances.tsv",
                "tree method a b sites p jc truth_jc path",
                [label, key, i, j, n, p, d, truth_dm[i, j][2], tree.distance(i, j)],
            )
        nj = infer(names, dm)
        missing = extra = rf_value = None
        if nj:
            Phylo.write(nj, folder / f"{key}.nwk", "newick")
            missing, extra = _split_differences(tree, nj)
            rf_value = (len(missing) + len(extra)) / (2 * (len(names) - 3))
        if self.version is not None:
            table(
                self.out / "splits.tsv", "tree method missing extra",
                [label, key, *(json.dumps(sorted(v)) if nj else None for v in (missing, extra))],
            )
        x, y = (
            np.array(
                [
                    (truth_dm[k][2], v[2])
                    for k, v in dm.items()
                    if v[2] is not None and truth_dm[k][2] is not None
                ]
            )
            .reshape(-1, 2)
            .T
        )
        table(
            self.out / "trees.tsv",
            "tree method valid_pairs rf bias mae slope pearson",
            [
                label,
                key,
                len(x),
                rf_value,
                np.mean(y - x) if len(x) else None,
                np.mean(abs(y - x)) if len(x) else None,
                np.polyfit(x, y, 1)[0] if len(x) > 1 and np.ptp(x) else None,
                np.corrcoef(x, y)[0, 1]
                if len(x) > 1 and np.ptp(x) and np.ptp(y)
                else None,
            ],
        )

    def project(self, ref):
        keep = np.frombuffer(self.truth[ref].encode(), dtype="S1") != b"-"
        projected = matrices({
            name: np.frombuffer(row.encode(), dtype="S1")[keep].tobytes().decode()
            for name, row in self.truth.items()
        })
        self.save("P_" + ref, projected, self.t)
        table(
            self.out / "lost.tsv", "tree ref shared_lost",
            [self.folder.name, ref, int((self.shared & ~keep).sum())],
        )
        return projected

    def star(self, mode, ref, msa, homologs, directions, projected, strategies):
        key = f"W_{mode}_{ref}"
        observed = matrices(msa)
        dev = self.version is not None
        target = self.out / ("pairs.tsv" if dev else "star_pairs.tsv")
        fields = "tree strategy reference a b truth_sites pred tp f1 T P W" + (" version" if dev else "")
        pairs = score_projected_pairs(self.sites, homologs, directions, truth_matrix=self.t)
        for a, b, tp, predicted, truth, f1 in pairs:
            if observed[a, b][0] != predicted:
                raise ValueError(f"{key} {a}/{b}: projected-column count disagrees with mapping")
            for strategy in strategies:
                row = [self.folder.name, strategy, ref, a, b, truth, predicted, tp, f1,
                       self.t[a, b][2], projected[a, b][2], observed[a, b][2]]
                if dev:
                    row.append(self.version)
                table(target, fields, row)
        fasta(self.folder / f"{key}.fa", msa)
        self.save(key, observed, self.t)
        return observed


def experiment(run, seed, height):
    args = run.args
    label = f"s{seed}_h{height}"
    folder = run.out / label
    tree, data = generate_tree(args, seed, height, folder, folder)
    names = list(data)
    sequences = {name: value[0] for name, value in data.items()}
    scores = TreeScores(run.out, folder, tree, sequences, {i: v[1] for i, v in data.items()})
    save, t = scores.save, scores.t
    avg = {i: np.mean([v[2] for pair, v in t.items() if i in pair]) for i in names}
    auto = select_reference(sequences, reference="auto", circular=True)
    if auto.reference is None:
        raise ValueError("automatic 15-mer reference selection has no finite candidate")
    auto_ref = auto.reference
    refs = list(
        dict.fromkeys(
            [names[0], auto_ref, min(avg, key=avg.get), max(avg, key=avg.get)]
        )
    )
    raw_digest = digest(folder / "raw.fa")
    for candidate in sorted(auto.scores, key=lambda name: auto.ranks[name]):
        table(
            run.out / "choices.tsv",
            "tree strategy id ref score rank selected valid_windows unique_kmers selection_s input_sha256",
            [
                label,
                "auto15",
                candidate,
                auto_ref,
                auto.scores[candidate],
                auto.ranks[candidate],
                int(candidate == auto_ref),
                auto.valid_windows[candidate],
                auto.unique_kmers[candidate],
                auto.elapsed_seconds,
                raw_digest,
            ],
        )
    truth_projections = {r: scores.project(r) for r in refs}
    save("P_fixed", truth_projections[names[0]], t)
    save("P_auto", truth_projections[auto_ref], t)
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
        selected = refs if mode == "raw" else list(dict.fromkeys([names[0], auto_ref]))
        if mode == "raw":
            todo = list(itertools.combinations(names, 2))
            todo.extend((i, j) for i in selected for j in names if j < i)
        else:
            todo = [(i, j) for i in selected for j in names if j != i]
        rows = {i: {i: inputs[i][0]} for i in selected}
        homologs = {i: {i: inputs[i][1]} for i in selected}
        directions = {
            i: {i: np.ones(len(inputs[i][1]), dtype=bool)} for i in selected
        }

        def align(pair, mode=mode, paths=paths, inputs=inputs):
            i, j = pair
            result = run.pair(f"{label}.{mode}.{i}.{j}", paths[i], paths[j])
            if result is None:
                return None, None, None, None
            parsed, proj = result
            s, x = inputs[i]
            _, y = inputs[j]
            sign = expected_alignment_strand(mode, i, j, names[0])
            tp = sum(
                x[r] == y[q] and st == sign for _, _, r, st, q in parsed["aligned"]
            )
            expected = len(np.intersect1d(x, y, assume_unique=True))
            table(
                run.out / "pairs.tsv",
                "tree mode ref a b tp pred truth f1",
                [label, mode, i, i, j, tp, len(parsed["aligned"]), expected,
                 2 * tp / (expected + len(parsed["aligned"])) if expected + len(parsed["aligned"]) else None],
            )
            mapped = np.zeros(len(s), dtype=np.int64)
            forward = np.zeros(len(s), dtype=bool)
            for _, _, r, strand, q in parsed["aligned"]:
                mapped[r] = y[q]
                forward[r] = strand == "+"
            return distance(s, proj[i]), proj[i], mapped, forward

        direct = {}
        with ThreadPoolExecutor(args.jobs) as pool:
            for (i, j), (d, row, mapped, forward) in zip(todo, pool.map(align, todo)):
                if i < j:
                    direct[i, j] = d or (0, None, None)
                if i in rows and row is not None:
                    rows[i][j] = row
                    homologs[i][j] = mapped
                    directions[i][j] = forward
        if mode == "raw":
            save("D", direct, t)
        for r, msa in rows.items():
            if len(msa) != len(names):
                continue
            strategies = []
            if mode == "raw":
                if r == names[0]:
                    strategies.append("fixed")
                if r == auto_ref:
                    strategies.append("auto15")
                if not strategies:
                    strategies.append("diagnostic")
            observed_dm = scores.star(
                mode, r, msa, homologs[r], directions[r], truth_projections[r], strategies
            )
            if mode == "raw" and r == names[0]:
                save("W_raw_fixed", observed_dm, t)
            if mode == "raw" and r == auto_ref:
                save("W_raw_auto", observed_dm, t)
    unique = {i: s[: int((x > 0).sum())] for i, (s, x, k) in data.items()}
    # Use the same unprojected one-IR input and truth for both tools.
    single = scores.single_copy_truth()
    t_single = matrices(single)
    save("T_single", t_single, t_single)

    def project(msa):
        mask = np.frombuffer(msa[names[0]].encode(), dtype="S1") != b"-"
        return matrices(
            {
                i: np.frombuffer(s.encode(), dtype="S1")[mask].tobytes().decode()
                for i, s in msa.items()
            }
        )

    p_single = project(single)
    save("P_single", p_single, t_single)
    paths = {i: fasta(folder / f"single.{i}.fa", {i: s}) for i, s in unique.items()}
    ref = names[0]

    def linear(q):
        result = run.pair(f"{label}.single.{ref}.{q}", paths[ref], paths[q], False)
        return result[1][ref] if result else None

    with ThreadPoolExecutor(args.jobs) as pool:
        rows = {ref: unique[ref], **dict(zip(names[1:], pool.map(linear, names[1:])))}
    if None not in rows.values():
        fasta(folder / "W_single.fa", rows)
        save("W_single", matrices(rows), t_single)
    mafft = run.mafft(label + ".mafft", unique)
    if mafft:
        save("MAFFT_single", matrices(mafft), t_single)
        save("MAFFT_projected", project(mafft), t_single)
