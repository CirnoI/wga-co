"""Controlled stress cases and serial resource experiments."""

import csv
import itertools
import os
import random
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from bench_organelle import gen_seq, rc
from bench_suite import Run, fasta, table


def shuffle_dinuc(s, rng):
    edges = {c: [] for c in "ACGT"}
    for x, y in itertools.pairwise(s):
        edges[x].append(y)
    for adj in edges.values():
        rng.shuffle(adj)
    stack = [s[0]]
    out = []
    while stack:
        adj = edges[stack[-1]]
        if adj:
            stack.append(adj.pop())
        else:
            out.append(stack.pop())
    return "".join(reversed(out))


def substitute(s, rate, phase, rng):
    text = list(s)
    count = round(len(s) * rate)
    if phase:
        third = list(range(2, len(s), 3))
        n = min(round(count * 0.8), len(third))
        pos = rng.sample(third, n) + rng.sample(
            [i for i in range(len(s)) if i % 3 != 2], count - n
        )
    else:
        pos = rng.sample(range(len(s)), count)
    for i in sorted(pos):
        text[i] = rng.choice("ACGT".replace(text[i], ""))
    return "".join(text)


def cases(seed, quick, negative):
    n = 2000 if quick else 10000
    m = n // 2
    for at in [0.7, 0.88] if quick else [0.5, 0.7, 0.82, 0.88]:
        rng = random.Random(seed)
        r = gen_seq(rng, n, at)
        for d, phase in itertools.product(
            [0.15, 0.35] if quick else [0.05, 0.15, 0.25, 0.35, 0.45], [False, True]
        ):
            q = substitute(r, d, phase, random.Random(seed + 1))
            yield f"sub_{at}_{d}_{int(phase)}", r, q, 0, n, 0, "+", None
    rng = random.Random(seed)
    r = gen_seq(rng, n, 0.7)
    for k in [30, 50, 60, 75, 105, 150, 500, 2000]:
        s = gen_seq(rng, k, 0.6)
        q = substitute(s, 0.2, False, rng)
        for flanks in ["same", "unrelated"]:
            t = r if flanks == "same" else gen_seq(rng, n, 0.7)
            yield (
                f"{flanks}_{k}",
                r[:m] + s + r[m:],
                t[:m] + q + t[m:],
                m,
                m + k,
                m,
                "+",
                None,
            )
    for k in [1, 2, 20, 51, 99, 100, 511, 512, 513, 999, 1000, 1001, 5000]:
        x = r[:m] + gen_seq(rng, k, 0.65) + r[m:]
        yield f"I_{k}", r, x, m, n, m + k, "+", ("I", k)
        yield f"D_{k}", x, r, m + k, n + k, m, "+", ("D", k)
    for k in [15, 30, 50, 120]:
        yield (
            f"inv_{k}",
            r,
            r[:m] + rc(r[m : m + k]) + r[m + k :],
            m,
            m + k,
            m,
            "-",
            None,
        )
    yield (
        "relocate",
        r,
        r[:m] + r[m + 250 :] + r[m : m + 250],
        m,
        m + 250,
        n - 250,
        "+",
        None,
    )
    yield "N_gap", r, r[:m] + "N" * 200 + r[m + 200 :], m + 200, n, m + 200, "+", None
    yield "chimera", r, r[:m] + gen_seq(rng, m, 0.7), 0, m, 0, "+", None
    for motif in ["A", "AT", "AATC"]:
        yield (
            "repeat_" + motif,
            r[:m] + motif * 30 + r[m:],
            r[:m] + motif * 40 + r[m:],
            m + 30 * len(motif),
            n + 30 * len(motif),
            m + 40 * len(motif),
            "+",
            ("I", 10 * len(motif)),
        )
    if negative:
        yield from negatives(seed, n)


def negatives(seed, n):
    rng = random.Random(seed)
    r = gen_seq(rng, n, 0.85)
    q = gen_seq(rng, n, 0.85)
    yield "neg_random", r, q, 0, 0, 0, "+", None
    yield "neg_dinuc", r, shuffle_dinuc(r, rng), 0, 0, 0, "+", None
    yield "neg_repeat", "AT" * 75 + r, "AT" * 75 + q, 0, 0, 0, "+", None


def refine(seed):
    rng = random.Random(seed)
    r = gen_seq(rng, 10000, 0.70)
    for rate in [0.35, 0.375, 0.40, 0.425, 0.45]:
        for phase in [False, True]:
            q = substitute(r, rate, phase, random.Random(seed + 1))
            yield f"sub_0.7_{rate}_{int(phase)}", r, q, 0, len(r), 0, "+", None
    other = gen_seq(rng, len(r), 0.7)
    for k in [75, 85, 95, 105, 115, 125, 150]:
        s = gen_seq(rng, k, 0.6)
        q = substitute(s, 0.20, False, rng)
        yield (
            f"unrelated_{k}",
            r[:5000] + s + r[5000:],
            other[:5000] + q + other[5000:],
            5000,
            5000 + k,
            5000,
            "+",
            None,
        )


def stress(run, archived=False):
    args = run.args
    if archived:
        with (run.out / "runs.tsv").open() as f:
            usable = {
                r["id"]
                for r in csv.DictReader(f, delimiter="\t")
                if r["status"] in ("ok", "no_hits")
            }

    def one(task):
        seed, (name, r, q, start, end, anchor, sign, event) = task
        tag = f"{seed}.{name}"
        ref = run.out / f"{tag}.r.fa"
        qry = run.out / f"{tag}.q.fa"
        if archived:
            if tag not in usable:
                return
            from bench_suite import read

            if read(ref) != {"r": r} or read(qry) != {"q": q}:
                raise ValueError(f"{tag} inputs changed")
            res = Run.validate_pair(
                run.out / "logs" / f"{tag}.out", None, ref, qry, tag, False
            )
        else:
            res = run.pair(
                tag, fasta(ref, {"r": r}), fasta(qry, {"q": q}), False, project=False
            )
        if res is None:
            return
        parsed = res[0]
        region = q[anchor : anchor + end - start]
        if sign == "-":
            region = rc(region)
        seeds = sum(
            r[i : i + 9] == region[i - start : i - start + 9]
            for i in range(start, end - 8)
        )
        tp = outside = fp = 0
        missed = set(range(start, end))
        false_sites = set()
        for _, _, i, st, j in parsed["aligned"]:
            if start <= i < end:
                if st == sign and j == anchor + (
                    i - start if sign == "+" else end - 1 - i
                ):
                    tp += 1
                    missed.discard(i)
            else:
                outside += 1
            if name.startswith("neg_") and (
                name != "neg_repeat" or i >= 150 or j >= 150
            ):
                fp += 1
                false_sites.add(i)
        for kind, sites in [("miss", missed), ("negative", false_sites)]:
            for _, group in itertools.groupby(
                enumerate(sorted(sites)), lambda p: p[1] - p[0]
            ):
                span = [v for _, v in group]
                table(
                    run.out / "intervals_stress.tsv",
                    "seed case reason start end length",
                    [seed, name, kind, span[0], span[-1] + 1, len(span)],
                )
        hit = None
        if event:
            op, length = event
            a, b = (
                start - (length if op == "D" else 0),
                anchor - (length if op == "I" else 0),
            )
            hit = int(
                any(
                    e.strand == "+"
                    and e.kind == op
                    and e.length == length
                    and max(abs(e.r - a), abs(e.q - b)) <= 10
                    for e in parsed["strict_events"]
                )
            )
        nevents = len(parsed["strict_events"])
        table(
            run.out / ("rescored.tsv" if archived else "stress.tsv"),
            "seed case length seed9 tp recall aligned_outside event_hit pred_events blocks fp_bp fp_per_mb event_f1",
            [
                seed,
                name,
                end - start,
                seeds,
                tp,
                tp / (end - start) if end > start else None,
                outside,
                hit,
                nevents,
                parsed["n_prim"],
                fp if not end else None,
                1e6 * fp / len(r) if not end else None,
                2 * hit / (1 + nevents) if event else None,
            ],
        )

    tasks = [
        (seed, case)
        for seed in args.seeds
        for case in (
            refine(seed) if args.panel == "refine" else cases(seed, args.quick, True)
        )
    ]
    if not args.quick and args.panel == "stress":
        tasks.extend(
            (i, c)
            for i in range(41001, 41031)
            if i not in args.seeds
            for c in negatives(i, 10000)
        )
    with ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(one, tasks))


def rescore(folder: Path):
    import json

    args = SimpleNamespace(**json.loads((folder / "config.json").read_text())["args"])
    if args.panel not in ("stress", "refine"):
        raise ValueError("requires a stress archive")
    for name in ["rescored.tsv", "intervals_stress.tsv"]:
        (folder / name).unlink(missing_ok=True)
    stress(SimpleNamespace(args=args, out=folder), True)


def batch(run):
    """Benchmark fixed vs all-pairs-selected references under a shared CPU budget."""
    from bench_tree import distance

    args = run.args
    budget = min(len(os.sched_getaffinity(0)), args.threads)
    workers = [w for w in [1, 2, 4, 8, 16, 24] if w <= budget and budget % w == 0]
    if budget not in workers:
        workers.append(budget)
    counts = args.counts or ([5] if args.quick else [5, 10, 20, 50])
    for n in args.sizes or ([4000] if args.quick else [150000]):
        rng = random.Random(args.seeds[0])
        ancestor = gen_seq(rng, n, 0.65)
        names = [f"sp{i:02}" for i in range(max(counts))]
        seqs = {name: substitute(ancestor, 0.06, False, rng) for name in names}
        paths = {i: fasta(run.out / f"{n}.{i}.fa", {i: s}) for i, s in seqs.items()}
        for count in counts:
            group = names[:count]
            for w in workers:
                threads = budget // w
                with ThreadPoolExecutor(w) as pool:

                    def compare(
                        job,
                        n=n,
                        count=count,
                        w=w,
                        paths=paths,
                        threads=threads,
                        seqs=seqs,
                    ):
                        stage, i, j = job
                        res = run.pair(
                            f"{n}.{count}.{w}.{stage}.{i}.{j}",
                            paths[i],
                            paths[j],
                            threads=threads,
                        )
                        if res is None:
                            return None
                        return distance(seqs[i], res[1][i])[1]

                    def measure(
                        stage,
                        pairs,
                        pool=pool,
                        compare=compare,
                        n=n,
                        count=count,
                        w=w,
                        threads=threads,
                    ):
                        start = time.monotonic()
                        results = list(
                            pool.map(compare, ((stage, i, j) for i, j in pairs))
                        )
                        wall = time.monotonic() - start
                        valid = sum(x is not None for x in results)
                        table(
                            run.out / "batch.tsv",
                            "size taxa jobs threads stage pairs valid wall_s valid_pairs_hour",
                            [
                                n,
                                count,
                                w,
                                threads,
                                stage,
                                len(results),
                                valid,
                                wall,
                                3600 * valid / wall,
                            ],
                        )
                        return wall, results

                    def project(stage, ref, measure=measure, group=group):
                        return measure(stage, [(ref, j) for j in group if j != ref])

                    fixed, _ = project("fixed", group[0])
                    pairs = list(itertools.combinations(group, 2))
                    selection, dist = measure("selection", pairs)
                    ref = total = None
                    if None not in dist:
                        means = {
                            i: np.mean([v for pair, v in zip(pairs, dist) if i in pair])
                            for i in group
                        }
                        ref = min(means, key=means.get)
                        proj, values = project("selected", ref)
                        if None not in values:
                            total = selection + proj
                    table(
                        run.out / "backbones.tsv",
                        "size taxa jobs threads fixed_reference selected_reference fixed_s auto_s",
                        [n, count, w, threads, group[0], ref, fixed, total],
                    )


def scale(run):
    args = run.args
    rng = random.Random(args.seeds[0])
    sizes = args.sizes or ([16000] if args.quick else [16000, 150000, 500000, 2000000])
    threads = [
        t
        for t in [1, 2, 4, 8, 16, 24]
        if t <= min(len(os.sched_getaffinity(0)), args.threads)
    ]
    repeat = args.repeats or (2 if args.quick else 5)
    for n in sizes:
        for high in [False, True]:
            s = gen_seq(rng, n, 0.65)
            if high:
                s = "".join(s[:200] + s[i + 200 : i + 2000] for i in range(0, n, 2000))[
                    :n
                ]
            q = substitute(s, 0.12, False, rng)
            key = f"{n}.{int(high)}"
            rpath = fasta(run.out / f"{key}.r.fa", {"r": s})
            qpath = fasta(run.out / f"{key}.q.fa", {"q": q})
            configs = [(t, 1, "uncapped") for t in threads] + [
                (threads[-1], mod, mode)
                for mod, mode in [
                    (2, "uncapped"),
                    (3, "uncapped"),
                    (1, "drop"),
                    (1, "stride"),
                ]
            ]
            records = {c: [] for c in configs}
            for rep in range(repeat + 1):
                rng.shuffle(configs)
                for c in configs:
                    t, mod, mode = c
                    tag = f"{key}.{t}.{mod}.{mode}.{rep}"
                    cap = (
                        []
                        if mode == "uncapped"
                        else ["--occ-mode", mode, "--occ-cap", 4]
                    )
                    res = run.pair(
                        tag,
                        rpath,
                        qpath,
                        threads=t,
                        extra=["--mod", mod, *cap],
                        project=False,
                    )
                    if res is None:
                        continue
                    aligned = res[0]["aligned"]
                    tp = sum(st == "+" and x == y for _, _, x, st, y in aligned)
                    if rep:
                        with (run.out / "runs.tsv").open() as f:
                            row = list(csv.DictReader(f, delimiter="\t"))[-1]
                        records[c].append(
                            (
                                float(row["wall_s"]),
                                int(row["maxrss_kib"]),
                                2 * tp / (len(aligned) + n),
                            )
                        )
            base = records[1, 1, "uncapped"]
            for c, values in records.items():
                if not values:
                    continue
                w, rss, f1 = np.array(values).T
                speed = (
                    np.median(np.array(base)[:, 0]) / np.median(w)
                    if base and c[1:] == (1, "uncapped")
                    else None
                )
                table(
                    run.out / "scale.tsv",
                    "size repeated threads mod occ samples median_s q25 q75 rss_kib min_f1 speedup efficiency pairs_hour",
                    [
                        n,
                        int(high),
                        *c,
                        len(w),
                        np.median(w),
                        *np.quantile(w, [0.25, 0.75]),
                        np.median(rss),
                        min(f1),
                        speed,
                        speed / c[0] if speed else None,
                        3600 / np.median(w),
                    ],
                )
