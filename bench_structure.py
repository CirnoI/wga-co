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
MODES = (
    ("default", []),
    ("move_only", [MOVE]),
    ("inv_only", [INV]),
    ("both", [MOVE, INV]),
)


def independent_examples(count=20):
    """Independent v1.4 structural cases: inv50 (82001..) and move200+ (83001..), paired +/-."""
    for i in range(count):
        seed = 82001 + i
        rng = random.Random(seed)
        r = gen_seq(rng, 10000, 0.70)
        k = 50
        x = rng.randrange(500, 9000)
        q_fwd = r[:x] + rc(r[x : x + k]) + r[x + k :]
        yield "independent", "indep_inv50_fwd", seed, r, q_fwd, x, k, x, "-", "+"
        q_rev = rc(q_fwd)
        dest_rev = len(r) - x - k
        yield "independent", "indep_inv50_rev", seed, r, q_rev, x, k, dest_rev, "+", "-"

    for i in range(count):
        seed = 83001 + i
        rng = random.Random(seed)
        r = gen_seq(rng, 10000, 0.70)
        k = rng.randrange(200, 351)
        x = rng.randrange(500, 9000 - k)
        rest_len = len(r) - k
        candidates = [
            pos for pos in range(200, rest_len - 200) if abs(pos - x) >= 300
        ]
        dest = rng.choice(candidates)
        seq, rest = r[x : x + k], r[:x] + r[x + k :]
        for st, label in [("+", "indep_move200p_plus"), ("-", "indep_move200p_minus")]:
            q = rest[:dest] + (seq if st == "+" else rc(seq)) + rest[dest:]
            yield "independent", label, seed, r, q, x, k, dest, st, "+"


def examples(extra, independent=0):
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
    if independent:
        yield from independent_examples(independent)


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
    bp_0 = bp_2 = bp_10 = 0
    if k > 0:
        for line in paf.splitlines():
            f = line.split("\t")
            if len(f) < 12 or f[4] != strand:
                continue
            qs, qe, rs, re_ = int(f[2]), int(f[3]), int(f[7]), int(f[8])
            err = max(abs(rs - x), abs(re_ - (x + k)), abs(qs - dest), abs(qe - (dest + k)))
            if err == 0:
                bp_0 = bp_2 = bp_10 = 1
                break
            if err <= 2:
                bp_2 = bp_10 = 1
            elif err <= 10:
                bp_10 = 1
    return direction, len(correct), false_inv, wrong_bp, bp_0, bp_2, bp_10


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin", type=Path, default=Path("./wga3"))
    parser.add_argument(
        "--baseline", type=Path, help="frozen binary for bytewise default checks"
    )
    parser.add_argument("--extra", type=int, default=20)
    parser.add_argument(
        "--independent",
        type=int,
        default=0,
        help="number of independent v1.4 seed pairs (82001.. inv50 and 83001.. move200+)",
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    summary = defaultdict(lambda: [0] * 11)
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
                "bp_exact",
                "bp_2bp",
                "bp_10bp",
                "changed",
            ]
        )
        for group, name, seed, ref, qry, x, k, dest, strand, background in examples(
            args.extra, args.independent
        ):
            for label, seq in [("r", ref), ("q", qry)]:
                (directory / f"{label}.fa").write_text(f">{label}\n{seq}\n")
            case = (group, name, seed)
            outputs = {}
            for mode, flags in MODES:
                outputs[mode] = run(args.bin.resolve(), directory, ref, qry, flags)
            baseline = outputs["default"]
            if (
                args.baseline
                and run(args.baseline.resolve(), directory, ref, qry, []) != baseline
            ):
                raise ValueError(f"{case} default PAF changed")
            if group == "original":
                chosen = "inv_only" if name.startswith("inv") else "move_only"
                other = "move_only" if chosen == "inv_only" else "inv_only"
                if outputs[chosen] != outputs["both"]:
                    raise ValueError(f"{case} rescue switches interfere")
                if outputs[other] != baseline:
                    raise ValueError(f"{case} unrelated switch affected output")
            if not k:
                for mode in ("move_only", "inv_only", "both"):
                    if outputs[mode] != baseline:
                        failures.append((case, f"{mode} changed negative or control"))
            for mode, _ in MODES:
                paf = outputs[mode]
                direction, correct, false_inv, wrong, bp0, bp2, bp10 = score(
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
                        bp0,
                        bp2,
                        bp10,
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
                        bp0,
                        bp2,
                        bp10,
                        changed,
                    ]
                ):
                    stats[j] += val
                if (
                    mode == "both"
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
                "bp_exact",
                "bp_2bp",
                "bp_10bp",
                "changed",
            ]
        )
        for key, stats in sorted(summary.items()):
            rows.writerow([*key, *stats])
    if failures:
        raise ValueError(failures)
    print(
        "Validated",
        sum(v[0] for key, v in summary.items() if key[2] == "both"),
        "cases across 4 switch modes",
    )


if __name__ == "__main__":
    main()
