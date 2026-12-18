"""Linear 1to1 structural rescue regression. Run with --bin ./wga3 [--baseline OLD]."""

import argparse
import csv
import random
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

from bench_organelle import gen_seq, parse_paf_full, rc
from bench_stress import negatives
from bench_strict import replay

MOVE = "--rescue-relocation"
INV = "--rescue-short-inv"


def examples(extra):
    # Same deterministic r, q and coordinates as bench_stress.cases(21001..5, False, ...).
    for i in range(5 + extra):
        group = "original" if i < 5 else "extra"
        for j, k in enumerate([15, 30, 50, 120]):
            seed = 21001 + i if i < 5 else 41000 + j * 1000 + i
            rng = random.Random(seed)
            r = gen_seq(rng, 10000, 0.70)
            x = 5000 if i < 5 else rng.randrange(500, 9000)
            q = r[:x] + rc(r[x : x + k]) + r[x + k :]
            yield group, f"inv{k}", seed, r, q, x, k, x, "-", "+"
    for i in range(5):
        seed = 21001 + i
        r = gen_seq(random.Random(seed), 10000, 0.70)
        yield (
            "original",
            "move",
            seed,
            r,
            r[:5000] + r[5250:] + r[5000:5250],
            5000,
            250,
            9750,
            "+",
            "+",
        )
    for i in range(extra):
        for j, (k, x, dest) in enumerate(
            [(90, 3100, 0), (150, 620, 3300), (200, 3600, 850), (250, 2400, 4750)]
        ):
            seed = 51000 + j * 1000 + i
            r = gen_seq(random.Random(seed), 5000, 0.70)
            seq, rest = r[x : x + k], r[:x] + r[x + k :]
            for st in "+-":
                q = rest[:dest] + (seq if st == "+" else rc(seq)) + rest[dest:]
                yield "extra", f"move{k}{st}", seed, r, q, x, k, dest, st, "+"
                if j == 3 and st == "+":
                    yield "extra", "move_rc", seed, r, rc(q), x, k, 0, "-", "-"
        seed = 61000 + i
        rng = random.Random(seed)
        r = gen_seq(rng, 5000, 0.70)
        t = r[1800:1950]
        deleted = r[:1800] + r[1950:]
        copied = r[:3400] + t + r[3550:]
        for name, ref, qry in [
            ("deletion", r, deleted),
            ("unrelated_tail", r, deleted + gen_seq(rng, len(t), 0.70)),
            ("repeat_deleted", copied, copied[:1800] + copied[1950:]),
            ("duplicate", r, r + t),
            ("repeat_ambiguous", copied, copied[:1800] + copied[1950:] + t),
            ("unrelated_pocket", r, r[:1800] + gen_seq(rng, 50, 0.70) + r[1850:]),
            ("one_anchor", r, r[:1800] + rc(r[1800:1850]) + gen_seq(rng, 3150, 0.70)),
        ]:
            yield "control", name, seed, ref, qry, 0, 0, 0, "+", "+"
        for name, ref, qry, *_ in negatives(seed, 5000):
            yield "negative", name, seed, ref, qry, 0, 0, 0, "+", "+"


def run(binary, directory, ref, qry, flags):
    maf = directory / "out.maf"
    result = subprocess.run(
        [
            binary,
            "-t",
            "1",
            *flags,
            "--maf",
            maf,
            directory / "r.fa",
            directory / "q.fa",
        ],
        capture_output=True,
        text=True,
        check=True,
        timeout=60,
    )
    if "replayFail=0 " not in result.stderr or "[out] blocks=" not in result.stderr:
        raise RuntimeError(result.stderr)
    replay(result.stdout, {"r": ref}, {"q": qry}, (False, False), maf)
    return result.stdout


def score(paf, x, k, dest, strand, background):
    expected = {
        (x + i, strand, dest + (i if strand == "+" else k - 1 - i)) for i in range(k)
    }
    pairs = {(r, s, q) for _, _, r, s, q in parse_paf_full(paf)["aligned"]}
    direction = sum(x <= r < x + k and s == strand for r, s, q in pairs)
    correct = pairs & expected
    # A wrong-strand block counts once if it has no true coordinate in the target.
    false_inv = sum(
        f[4] != background
        and not any(int(f[7]) <= r < int(f[8]) for r, _, _ in correct)
        for f in (line.split("\t") for line in paf.splitlines())
    )
    wrong_bp = sum(
        s != background for r, s, q in pairs - expected if not x <= r < x + k
    )
    return direction, len(correct), false_inv, wrong_bp


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin", type=Path, default=Path("./wga3"))
    parser.add_argument(
        "--baseline", type=Path, help="frozen binary for bytewise default checks"
    )
    parser.add_argument("--extra", type=int, default=20)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    summary = defaultdict(lambda: [0] * 8)
    failures = []
    with (
        tempfile.TemporaryDirectory() as temp,
        (args.out / "cases.tsv").open("w") as file,
    ):
        directory = Path(temp)
        rows = csv.writer(file, delimiter="\t", lineterminator="\n")
        rows.writerow(
            [
                "group",
                "case",
                "seed",
                "start",
                "length",
                "dest",
                "strand",
                "mode",
                "direction_bp",
                "correct_bp",
                "false_inv",
                "wrong_strand_bp",
                "changed",
            ]
        )
        for group, name, seed, ref, qry, x, k, dest, strand, background in examples(
            args.extra
        ):
            for label, seq in [("r", ref), ("q", qry)]:
                (directory / f"{label}.fa").write_text(f">{label}\n{seq}\n")
            case = (group, name, seed)
            baseline = run(args.bin.resolve(), directory, ref, qry, [])
            if (
                args.baseline
                and run(args.baseline.resolve(), directory, ref, qry, []) != baseline
            ):
                raise ValueError(f"{case} default PAF changed")
            enabled = run(args.bin.resolve(), directory, ref, qry, [MOVE, INV])
            if group == "original":
                chosen = INV if name.startswith("inv") else MOVE
                if run(args.bin.resolve(), directory, ref, qry, [chosen]) != enabled:
                    raise ValueError(f"{case} rescue switches interfere")
                if (
                    run(
                        args.bin.resolve(),
                        directory,
                        ref,
                        qry,
                        [INV if chosen == MOVE else MOVE],
                    )
                    != baseline
                ):
                    raise ValueError(f"{case} unrelated switch affected output")
            if not k and enabled != baseline:
                failures.append((case, "changed negative or control"))
            for mode, paf in [("default", baseline), ("enabled", enabled)]:
                direction, correct, false_inv, wrong = score(
                    paf, x, k, dest, strand, background
                )
                changed = int(paf != baseline)
                rows.writerow(
                    [
                        *case,
                        x,
                        k,
                        dest,
                        strand,
                        mode,
                        direction,
                        correct,
                        false_inv,
                        wrong,
                        changed,
                    ]
                )
                stats = summary[group, name, mode]
                for j, val in enumerate(
                    [
                        1,
                        k,
                        direction,
                        correct,
                        k > 0 and correct == k,
                        false_inv,
                        wrong,
                        changed,
                    ]
                ):
                    stats[j] += val
                if (
                    mode == "enabled"
                    and group == "original"
                    and k >= 50
                    and correct != k
                ):
                    failures.append((case, "incomplete original target"))
    with (args.out / "summary.tsv").open("w") as file:
        rows = csv.writer(file, delimiter="\t", lineterminator="\n")
        rows.writerow(
            [
                "group",
                "case",
                "mode",
                "cases",
                "target_bp",
                "direction_bp",
                "correct_bp",
                "complete",
                "false_inv",
                "wrong_strand_bp",
                "changed",
            ]
        )
        for key, stats in sorted(summary.items()):
            rows.writerow([*key, *stats])
    if failures:
        raise ValueError(failures)
    print(
        "Validated",
        sum(v[0] for key, v in summary.items() if key[2] == "enabled"),
        "cases",
    )


if __name__ == "__main__":
    main()
