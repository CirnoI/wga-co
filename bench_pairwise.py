#!/usr/bin/env python3
"""Pinned, serial, paired speed and coordinate-accuracy comparison."""

import argparse
import csv
import json
import os
import random
import re
import signal
import statistics
import subprocess
import time
from pathlib import Path

import bench_organelle as organelle
from bench_strict import Event, replay
from bench_suite import digest, fasta, read

ROOT = Path(__file__).resolve().parent
UPSTREAM_COMMIT = "cabb1e1b47b67f50ebfafdaf5293920d51bf5a6b"
TOOLS = ("wga_co", "upstream_wga_cp", "upstream_wga3")
REPLAY_TOOLS = ("wga_co",)
SUCCESS = ("ok", "no_hits")


def write_table(path, header, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def make_case(seed, length, cds_div, igs_div, at_mt=False, *, invert=True):
    rng = random.Random(seed)
    ref_parts, qry_parts = [], []
    sizes = [1000] * (length // 1000)
    if sum(sizes) < length:
        sizes.append(length - sum(sizes))
    invert_lo, invert_hi = ((6000, 8000) if at_mt else (100000, 112000))
    for index, size in enumerate(sizes):
        at = 0.82 if at_mt else (0.60 if index % 2 == 0 else 0.75)
        div = cds_div if at_mt or index % 2 == 0 else igs_div
        ref = organelle.gen_seq(rng, size, at)
        qry = []
        for base in ref:
            qry.append(rng.choice([b for b in "ACGT" if b != base]) if rng.random() < div else base)
        qry = "".join(qry)
        ref_parts.append(ref)
        qry_parts.append(qry)
    refseq, qryseq = "".join(ref_parts), "".join(qry_parts)
    if not invert:
        invert_lo = invert_hi = 0
    invert_hi = min(invert_hi, length)
    qryseq = qryseq[:invert_lo] + organelle.rc(qryseq[invert_lo:invert_hi]) + qryseq[invert_hi:]
    truth = {
        (rpos, "-", invert_lo + invert_hi - 1 - rpos)
        if invert_lo <= rpos < invert_hi
        else (rpos, "+", rpos)
        for rpos in range(length)
    }
    assert len(refseq) == len(qryseq) == len(truth) == length
    return refseq, qryseq, truth


def make_indel_case():
    ref, qry, _ = make_case(99005, 16000, 0.04, 0.12, invert=False)
    i, d, ins, loss = 4000, 11000, "ATCGTTGACCTGACGTA", 11
    qry = qry[:i] + ins + qry[i:d] + qry[d + loss:]
    truth = {
        (r, "+", r + (len(ins) if r >= i else 0) - (loss if r >= d + loss else 0))
        for r in range(len(ref)) if not d <= r < d + loss
    }
    gaps = [Event("ref", "qry", "+", "I", i, i, len(ins)),
            Event("ref", "qry", "+", "D", d, d + len(ins), loss)]
    return ref, qry, truth, gaps


def parse_records(text, local, refs=None, qrys=None):
    """Check the pinned tools' linear primary output before expanding any path."""
    records = []
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 12 or not f[0] or not f[5] or f[4] not in ("+", "-"):
            raise ValueError("malformed PAF record or strand")
        numbers = f[1:4] + f[6:12]
        if not all(x.isascii() and x.isdecimal() for x in numbers):
            raise ValueError("non-numeric PAF field")
        lq, qs, qe, lr, rs, re_, matches, length, mapq = map(int, numbers)
        if not (0 <= qs < qe <= lq and 0 <= rs < re_ <= lr and mapq <= 255
                and matches <= length and max(qe - qs, re_ - rs) <= length <= qe - qs + re_ - rs):
            raise ValueError("invalid PAF bounds or counts")
        if refs is not None and (lr != len(refs.get(f[5], "")) or lq != len(qrys.get(f[0], ""))):
            raise ValueError("PAF record name or length differs from input")
        if local:
            tags = {t[:2]: t for t in f[12:]}
            if len(tags) != len(f[12:]) or tags.get("tp", "tp:A:P") != "tp:A:P":
                raise ValueError("duplicate tag or unexpected non-primary block")
            cg = tags.get("cg", "")
            if not re.fullmatch(r"cg:Z:(?:[1-9][0-9]*[=XMID])+", cg):
                raise ValueError("invalid or missing CIGAR")
            # Bound every operation before replay allocates gap strings.
            ops = [(int(n), op) for n, op in re.findall(r"(\d+)([=XMID])", cg)]
            if (sum(n for n, op in ops if op != "I") != re_ - rs
                    or sum(n for n, op in ops if op != "D") != qe - qs
                    or sum(n for n, op in ops) != length):
                raise ValueError("CIGAR does not consume declared spans")
        elif length != max(qe - qs, re_ - rs):
            raise ValueError("inconsistent upstream block length")
        elif len(f) not in (12, 14):
            raise ValueError("unexpected upstream field count")
        elif len(f) == 14 and (not re.fullmatch(r"cm:i=[0-9]+", f[12])
              or not re.fullmatch(r"id:f=(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)", f[13])
              or not 0 <= float(f[13][5:]) <= 1):
            raise ValueError("unexpected upstream tags")
        records.append(f)
    return records


def prediction_pairs(text, local, *, records=None):
    if records is None:
        records = parse_records(text, local)
    if local:
        parsed = organelle.parse_paf_full(text)
        return [(r, strand, q) for _, _, r, strand, q in parsed["aligned"]], len(records), 0
    pairs, span_delta = [], 0
    for fields in records:
        qs, qe = map(int, fields[2:4])
        strand = fields[4]
        rstart, rend = map(int, fields[7:9])
        rspan, qspan = rend - rstart, qe - qs
        span_delta += abs(rspan - qspan)
        n = min(rspan, qspan)
        for i in range(n):
            qpos = qs + i if strand == "+" else qe - 1 - i
            pairs.append((rstart + i, strand, qpos))
    return pairs, len(records), span_delta


def score_pairs(predicted, truth):
    seen = set()
    tp = 0
    for item in predicted:
        if item in truth and item not in seen:
            tp += 1
            seen.add(item)
    precision = tp / len(predicted) if predicted else 0.0
    recall = tp / len(truth) if truth else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return precision, recall, f1, tp, len(predicted), len(truth)


def covered_span(records):
    by_ref = {}
    for fields in records:
        by_ref.setdefault(fields[5], []).append((int(fields[7]), int(fields[8])))
    covered = 0
    for intervals in by_ref.values():
        end = -1
        for lo, hi in sorted(intervals):
            covered += max(0, hi - max(lo, end))
            end = max(end, hi)
    return covered


def spans(text):
    """Backward-compatible block count and unioned reference span helper."""
    records = parse_records(text, False)
    return len(records), covered_span(records)


def exit_status(tool, code, stdout, stderr):
    """Exit 1 also means input errors in both pinned upstream executables."""
    if re.search(r"(?im)^\s*(?:error|fatal|usage):", stderr):
        return f"exit_{code}" if code else "validation_error"
    if tool in TOOLS and tool not in REPLAY_TOOLS and code == 1 and not stdout:
        last = stderr.rstrip().split("\n")[-1]
        if re.fullmatch(r"WARN: 无锚点（-f \d+ 过高？）", last) or re.match(r"^\[out\] blocks=0(?: |$)", last):
            return "no_hits"
    if code:
        return f"exit_{code}"
    if tool in REPLAY_TOOLS and not stdout and re.search(r"(?m)^\[out\] blocks=0 status=no_hits(?: |$)", stderr):
        return "no_hits"
    return "ok" if stdout else "validation_error"


def validate_output(tool, status, stdout, stderr, refs, qrys):
    local = tool in REPLAY_TOOLS
    records = parse_records(stdout, local, refs, qrys)
    if status not in SUCCESS or bool(records) != (status == "ok"):
        raise ValueError("output disagrees with exit status")
    reports = [line for line in stderr.splitlines() if line.startswith("[out]")]
    if local:
        if re.findall(r"(?<!\S)replayFail=(\S+)", stderr) != ["0"]:
            raise ValueError("missing or failed engine replay")
        expected = f"[out] blocks={len(records)} status={status}"
    elif status == "no_hits" and not reports:
        # Upstream returns before [out] when it has no anchors.
        if exit_status(tool, 1, stdout, stderr) != "no_hits":
            raise ValueError("unconfirmed upstream zero hits")
        return records, []
    else:
        expected = f"[out] blocks={len(records)}"
    if len(reports) != 1 or not (reports[0] + " ").startswith(expected + " "):
        raise ValueError("missing or inconsistent engine block count/status")
    events = replay(stdout, refs, qrys, circular=(False, False)) if local else []
    return records, events


def run_one(tool, ref, qry, args, tag):
    if tool == "wga_co":
        cmd = [args.wga, "--linear", "-t", "1", ref, qry]
    else:
        exe = args.upstream / ("wga_cp" if tool == "upstream_wga_cp" else "wga3")
        cmd = [exe, "-t", "1", "-f", "400", ref, qry]
    affinity = sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else []
    cpu = affinity[0] if affinity else None
    usage = args.out / "logs" / f"{tag}.time"
    stdout_path = args.out / "logs" / f"{tag}.out"
    stderr_path = args.out / "logs" / f"{tag}.err"
    start = time.perf_counter()
    with stdout_path.open("w") as out, stderr_path.open("w") as err:
        wrapped = ["/usr/bin/time", "-q", "-f", "%U\t%S\t%M", "-o", usage, *cmd]
        proc = subprocess.Popen(
            wrapped,
            stdout=out,
            stderr=err,
            start_new_session=True,
            preexec_fn=(lambda: os.sched_setaffinity(0, {cpu})) if cpu is not None else None,
        )
        try:
            proc.wait(timeout=args.timeout)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            return cmd, "timeout", time.perf_counter() - start, None, None, "", ""
    wall = time.perf_counter() - start
    timing = usage.read_text().splitlines() if usage.exists() else []
    cpu_s = rss = None
    if timing:
        try:
            user, system, peak = timing[-1].split("\t")
            cpu_s, rss = float(user) + float(system), int(peak)
        except ValueError:
            pass  # Preserve exit status even when GNU time has no valid sample.
    stdout = stdout_path.read_text(errors="replace")
    stderr = stderr_path.read_text(errors="replace")
    status = exit_status(tool, proc.returncode, stdout, stderr)
    return cmd, status, wall, cpu_s, rss, stdout, stderr


def build_inputs(out):
    inputs = out / "inputs"
    inputs.mkdir()
    specs = [
        ("cp_low", 99001, 153000, 0.04, 0.12, False),
        ("cp_mid", 99002, 153000, 0.12, 0.28, False),
        ("cp_high", 99003, 153000, 0.22, 0.38, False),
        ("mt_high_at", 99004, 16000, 0.22, 0.22, True),
    ]
    cases, truths = [], {}

    def add(name, refseq, qryseq, truth):
        ref = fasta(inputs / f"{name}.ref.fa", {"ref": refseq})
        qry = fasta(inputs / f"{name}.qry.fa", {"qry": qryseq})
        cases.append((name, ref, qry))
        truths[name] = truth

    for invert in (True, False):
        for name, *params in specs:
            add(name if invert else name + "_collinear", *make_case(*params, invert=invert))
    ref, qry, truth, gaps = make_indel_case()
    add("cp_indel", ref, qry, truth)
    truth_rows = ((name, *column) for name, truth in truths.items() for column in sorted(truth))
    write_table(inputs / "truth.tsv", "case ref_pos strand qry_pos", truth_rows)
    write_table(inputs / "gaps.tsv", "case kind strand ref_pos qry_pos length",
                (("cp_indel", e.kind, e.strand, e.r, e.q, e.length) for e in gaps))
    return cases, truths, {"cp_indel": gaps}


def gap_columns(events):
    # Linear anchors can equal the record length. Never wrap them to zero.
    return [(e.kind, e.strand, e.r + i * (e.kind == "D"), e.q + i * (e.kind == "I"))
            for e in events for i in range(e.length)]


def run_cases(args, cases, truths, gap_truths):
    runs, metrics, real, errors = [], [], [], []
    for index, (name, ref, qry) in enumerate(cases):
        refs, qrys = read(ref), read(qry)
        synthetic = name in truths
        suite = "accuracy" if synthetic else "real"
        tools = REPLAY_TOOLS if name in gap_truths else TOOLS
        for rep in range(-1, args.repeats):
            shift = (rep + (0 if synthetic else index)) % len(tools) if rep >= 0 else 0
            for tool in tools[shift:] + tools[:shift]:
                tag = f"warmup.{name}.{tool}" if rep < 0 else f"{suite}.{name}.{tool}.r{rep}"
                cmd, status, wall, cpu_s, rss, stdout, stderr = run_one(tool, ref, qry, args, tag)
                records, events = [], []
                reason = "see stderr log"
                if status in SUCCESS:
                    try:
                        records, events = validate_output(tool, status, stdout, stderr, refs, qrys)
                    except ValueError as exc:
                        status, reason = "validation_error", str(exc)
                if status not in SUCCESS:
                    errors.append([tag, status, reason])
                if rep < 0:
                    continue
                command = json.dumps(cmd, default=str)
                blocks = len(records) if status in SUCCESS else None
                if synthetic:
                    delta = None
                    if status in SUCCESS:
                        pred, _, delta = prediction_pairs(stdout, tool in REPLAY_TOOLS, records=records)
                        scores = score_pairs(pred, truths[name])
                        full = (None,) * 6
                        if name in gap_truths:
                            full = score_pairs(pred + gap_columns(events),
                                               truths[name] | set(gap_columns(gap_truths[name])))
                        metrics.append([name, tool, rep, *scores, delta, *full])
                    runs.append([suite, name, tool, rep, status, wall, cpu_s, rss, blocks, delta, command])
                else:
                    covered = covered_span(records) if status in SUCCESS else None
                    coverage = covered / sum(map(len, refs.values())) if covered is not None else None
                    real.append([name, tool, rep, status, wall, cpu_s, rss, blocks, covered, coverage, command])
    return runs, metrics, real, errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--wga", type=Path, default=ROOT / "wga3")
    parser.add_argument("--upstream", type=Path, default=ROOT / "bench_runs/upstream/wga/cp")
    parser.add_argument("--real-data", type=Path, default=ROOT / "bench_runs/p1")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--timeout", type=int, default=3600)
    args = parser.parse_args()
    args.wga, args.upstream = args.wga.resolve(), args.upstream.resolve()
    args.real_data, args.out = args.real_data.resolve(), args.out.resolve()
    if args.repeats < 1 or args.timeout < 1 or not args.wga.is_file():
        parser.error("positive --repeats, --timeout and a valid --wga are required")
    if any(not (args.upstream / x).is_file() for x in ("wga_cp", "wga3")):
        parser.error("compile upstream wga_cp and wga3 from the pinned source first")
    source_root = args.upstream
    try:
        commit = subprocess.check_output(
            ["git", "-C", source_root, "rev-parse", "HEAD"], text=True
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        parser.error("--upstream must be inside the pinned upstream Git checkout")
    if commit != UPSTREAM_COMMIT:
        parser.error(f"expected upstream commit {UPSTREAM_COMMIT}, got {commit}")
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out / "logs").mkdir()
    cases, truths, gap_truths = build_inputs(args.out)
    tool_hashes = {"wga_co": digest(args.wga)}
    tool_hashes.update({x: digest(args.upstream / x) for x in ("wga_cp", "wga3")})
    source_hashes = {
        "upstream_commit": UPSTREAM_COMMIT,
        "upstream_wga_cp.cpp": digest(args.upstream / "wga_cp.cpp"),
        "upstream_wga3.cpp": digest(args.upstream / "wga3.cpp"),
        "wga3.cpp": digest(ROOT / "wga3.cpp"),
    }
    config = {
        "threads": 1,
        "jobs": 1,
        "cpu_affinity": sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
        "repeats": args.repeats,
        "warmups": 1,
        "timeout_s": args.timeout,
        "local_parameters": "native v1.2 defaults, --linear",
        "upstream_parameters": "pinned upstream command convention -t 1 -f 400",
        "accuracy_scope": "matched inversion and collinear controls, plus replay-only indel base and full-column scores",
        "replay_tools": REPLAY_TOOLS,
        "indel_cases": list(gap_truths),
        "tool_sha256": tool_hashes,
        "source": source_hashes,
        "python": __import__("sys").version,
    }
    real_pairs = [
        ("real_low", "NC_001879.2", "NC_007500.1"),
        ("real_mid", "NC_001879.2", "NC_008096.2"),
        ("real_high", "NC_001879.2", "NC_018552.1"),
    ]
    real_cases = []
    real_input_dir = args.out / "real_inputs"
    real_input_dir.mkdir()
    for label, ref_name, qry_name in real_pairs:
        ref = real_input_dir / f"{label}.ref.fa"
        qry = real_input_dir / f"{label}.qry.fa"
        ref.write_bytes((args.real_data / f"single.{ref_name}.fa").read_bytes())
        qry.write_bytes((args.real_data / f"single.{qry_name}.fa").read_bytes())
        real_cases.append((label, ref, qry))
    config["input_sha256"] = {
        str(path.relative_to(args.out)): digest(path)
        for path in [*(args.out / "inputs").iterdir(), *real_input_dir.glob("*.fa")]
    }
    config["benchmark_script_sha256"] = digest(Path(__file__))
    (args.out / "config.json").write_text(json.dumps(config, indent=2))
    run_rows, metric_rows, _, errors = run_cases(args, cases, truths, gap_truths)
    _, _, real_rows, real_errors = run_cases(args, real_cases, {}, {})
    errors.extend(real_errors)

    write_table(args.out / "runs.tsv", "suite case tool rep status wall_s cpu_s maxrss_kib blocks span_delta command", run_rows)
    write_table(args.out / "accuracy.tsv", "case tool rep precision recall f1 tp predicted truth span_delta full_precision full_recall full_f1 full_tp full_predicted full_truth", metric_rows)
    write_table(args.out / "real_speed.tsv", "case tool rep status wall_s cpu_s maxrss_kib blocks ref_covered ref_coverage command", real_rows)
    write_table(args.out / "errors.tsv", "tag status reason", errors)
    write_summary(args.out, run_rows, metric_rows, real_rows, args.repeats, errors)
    if errors:
        raise SystemExit(f"{len(errors)} failed attempts; see {args.out / 'errors.tsv'}")
    print(f"Completed {args.out}")


def median_text(rows, index, fmt, divisor=1):
    vals = [float(r[index]) / divisor for r in rows if r[index] not in (None, "", "NA")]
    return format(statistics.median(vals), fmt) if vals else "NA"


def write_summary(out, runs, metrics, real, repeats, errors=()):
    failed = sum(r[4] not in SUCCESS for r in runs) + sum(r[3] not in SUCCESS for r in real)
    total = len(runs) + len(real)
    warmup_failures = sum(r[0].startswith("warmup.") for r in errors)
    lines = [
        "# Paired pairwise benchmark",
        "",
        f"Fixed one CPU core, one process, one thread; one warmup and {repeats} measured runs per tool and case. Tool order rotates between repeats.",
        f"Failed measurements: {failed}/{total} ({failed / total if total else 0:.2%}). Failed warmups: {warmup_failures}. See errors.tsv for details.",
        "Only validated results enter means and medians. Confirmed no_hits count as zero recall and zero coverage.",
        "Synthetic base scores compare exact coordinates and strand. Each inversion fixture has a matched _collinear control.",
        "Upstream block coordinates are expanded only on no-indel fixtures. The indel fixture requires a replayable path and adds exact I/D columns on both axes to Full F1.",
        "Real-data rows measure speed and reference span only. Local CIGARs are replayed against both inputs. Upstream provides spans only.",
        "",
        "## Synthetic coordinate accuracy",
        "",
        "| Case | Tool | Valid | Precision | Recall | F1 | Full F1 | Median seconds | Median RSS MiB |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for case, tool in sorted({(r[1], r[2]) for r in runs}):
        attempts = [r for r in runs if r[1] == case and r[2] == tool]
        rs = [r for r in attempts if r[4] in SUCCESS]
        valid = {r[3] for r in rs}
        ms = [r for r in metrics if r[0] == case and r[1] == tool and r[2] in valid]
        scores = []
        for i in (3, 4, 5, 12):
            values = [float(r[i]) for r in ms if len(r) > i and r[i] not in (None, "", "NA")]
            scores.append(f"{statistics.mean(values):.5f}" if values else "NA")
        wall, rss = median_text(rs, 5, ".3f"), median_text(rs, 7, ".1f", 1024)
        lines.append(f"| {case} | {tool} | {len(rs)}/{len(attempts)} | {' | '.join(scores)} | {wall} | {rss} |")
    lines.extend(["", "## Real single-copy accessions", "", "| Pair | Tool | Valid | Median seconds | Median reference span | Median RSS MiB |", "|---|---|---:|---:|---:|---:|"])
    for case, tool in sorted({(r[0], r[1]) for r in real}):
        attempts = [r for r in real if r[0] == case and r[1] == tool]
        rows = [r for r in attempts if r[3] in SUCCESS]
        wall, cov = median_text(rows, 4, ".3f"), median_text(rows, 9, ".5%")
        rss = median_text(rows, 6, ".1f", 1024)
        lines.append(f"| {case} | {tool} | {len(rows)}/{len(attempts)} | {wall} | {cov} | {rss} |")
    (out / "summary.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
