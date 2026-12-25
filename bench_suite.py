"""Reproducible benchmark panels for wga-co. Run with --help for options."""

import argparse
import csv
import hashlib
import importlib.util
import itertools
import json
import math
import os
import platform
import re
import shutil
import signal
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from importlib.metadata import version
from pathlib import Path
from threading import Lock

import bench_organelle as old
from bench_real import ACCESSIONS, annotations, fetch, genes
from Bio import SeqIO
from Bio.Seq import reverse_complement

ROOT = Path(__file__).resolve().parent
TABLE_LOCK = Lock()
TELEMETRY = ("rawPairs", "kept", "coreTested", "extended", "skippedCovered", "replayFail", "blocks")
RUN_FIELDS = "id status wall_s cpu_s maxrss_kib " + " ".join(TELEMETRY)


def table(path, header, row):
    with TABLE_LOCK, path.open("a", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        if not f.tell():
            writer.writerow(header.split())
        writer.writerow(["NA" if x is None else x for x in row])


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fasta(path, records):
    old.write_fa(path, list(records.items()))
    return path


def read(path):
    with path.open() as stream:
        return {
            k: str(v.seq).upper()
            for k, v in SeqIO.to_dict(SeqIO.parse(stream, "fasta")).items()
        }


def pair_command(wga, r, q, circular, threads, extra, msa):
    cmd = [wga, "--circular" if circular else "--linear", "-t", threads, *extra]
    if msa is not None:
        cmd.extend(["--msa", msa])
    return [*cmd, r, q]


def alignment_status(log, stdout, stats):
    match = re.search(r"\[out\] blocks=(\d+) status=(\w+)", log)
    if (
        not match
        or stats.get("replayFail") != "0"
        or any(k not in stats for k in TELEMETRY)
    ):
        return "telemetry_error"
    blocks = int(match[1])
    if match[2] != ("ok" if blocks else "no_hits") or int(stats["blocks"]) != blocks:
        return "status_error"
    with stdout.open() as f:
        if sum(1 for line in f if line.strip() and not line.startswith("#")) != blocks:
            return "block_count_error"
    return match[2]


class Run:
    def __init__(self, args, *, task_dir=None):
        self.args = args
        self.out = args.out.resolve() if task_dir is None else task_dir
        self.out.mkdir(parents=True, exist_ok=False)
        self.logs = self.out / "logs"
        self.logs.mkdir()
        self.failed = []
        if task_dir is not None:  # Isolated attempt; the panel owns config.json.
            return
        files = [
            *ROOT.glob("bench*.py"),
            ROOT / "wga_star.py",
            args.wga,
            ROOT / "wga3.cpp",
            ROOT / "partition_baseline",
        ]
        if getattr(args, "input", None):
            files.append(args.input)
        if args.cp:
            files.extend(
                args.cp / x
                for x in [
                    "wga_cp",
                    "wga3",
                    "wga_cp.cpp",
                    "wga3.cpp",
                    "cp_prep.py",
                    "cp_tree.py",
                    "sim/sim_cp.py",
                ]
            )
        if shutil.which("mafft"):
            files.append(Path(shutil.which("mafft")))
        info = {
            "args": vars(args),
            "machine": platform.uname(),
            "python": sys.version,
            "packages": {k: version(k) for k in ("numpy", "biopython", "networkx")},
            "sha256": {str(p): digest(p) for p in files if p.is_file()},
        }
        (self.out / "config.json").write_text(json.dumps(info, indent=2, default=str))

    def command(self, tag, cmd, inputs, limit=None, *, env=None, memory_limit_bytes=None):
        prefix = self.logs / tag
        stdout = Path(f"{prefix}.out")
        stderr = Path(f"{prefix}.err")
        usage = Path(f"{prefix}.time")
        cmd = list(map(str, cmd))
        table(
            self.out / "manifest.tsv",
            "id command inputs_sha256",
            [tag, json.dumps(cmd), json.dumps({str(p): digest(p) for p in inputs})],
        )
        launch = ["/usr/bin/time", "-f", "%U %S %M", "-o", usage]
        preexec = None
        if memory_limit_bytes is not None:
            prlimit_bin = shutil.which("prlimit")
            if prlimit_bin:
                launch.extend([prlimit_bin, f"--as={int(memory_limit_bytes)}", "--"])
            else:
                import resource

                cap = int(memory_limit_bytes)
                preexec = lambda: resource.setrlimit(resource.RLIMIT_AS, (cap, cap))
        launch.extend(cmd)
        start = time.monotonic()
        status = "ok"
        with stdout.open("w") as out, stderr.open("w") as err:
            p = subprocess.Popen(
                launch,
                start_new_session=True,
                stdout=out,
                stderr=err,
                env=env,
                preexec_fn=preexec,
            )
            try:
                p.wait(timeout=limit or self.args.timeout)
                if p.returncode:
                    status = f"exit_{p.returncode}"
            except subprocess.TimeoutExpired:
                os.killpg(p.pid, signal.SIGKILL)
                p.wait()
                status = "timeout"
        wall = time.monotonic() - start
        times = usage.read_text().splitlines() if usage.exists() else []
        cpu = rss = None
        if times and status != "timeout":
            u, s, rss = times[-1].split()
            cpu = float(u) + float(s)
        log = stderr.read_text(errors="replace")
        stats = dict(re.findall(r"\b(\w+)=(\d+)\b", log))
        if cmd[0] == str(self.args.wga) and status == "ok":
            status = alignment_status(log, stdout, stats)
        elif Path(cmd[0]).name == "mafft":
            stats = {}
        table(
            self.out / "runs.tsv",
            RUN_FIELDS,
            [tag, status, wall, cpu, rss, *(stats.get(k) for k in TELEMETRY)],
        )
        if status not in ("ok", "no_hits"):
            self.failed.append(tag)
            return None
        return stdout

    def pair(
        self,
        tag,
        r,
        q,
        circular=True,
        threads=None,
        extra=(),
        project=True,
        *,
        env=None,
        memory_limit_bytes=None,
    ):
        msa = self.logs / f"{tag}.msa" if project else None
        cmd = pair_command(self.args.wga, r, q, circular, threads or self.args.threads, extra, msa)
        path = self.command(
            tag, cmd, [r, q], env=env, memory_limit_bytes=memory_limit_bytes
        )
        if path is None:
            return None
        try:
            return self.validate_pair(path, msa, r, q, tag, circular)
        except (ValueError, KeyError, IndexError, OSError, AssertionError) as e:
            table(self.out / "errors.tsv", "id reason", [tag, str(e)])
            self.failed.append(tag)
            return None

    @staticmethod
    def validate_pair(path, msa, r, q, tag, circular):
        from bench_strict import replay

        text = path.read_text()
        refs, queries = read(r), read(q)
        events = replay(text, refs, queries, (circular, circular))
        parsed = old.parse_paf_full(text)
        parsed["strict_events"] = events
        rows = read(msa) if msa else {}
        if msa:
            expected = {k: bytearray(b"-" * len(v)) for k, v in refs.items()}
            comp = str.maketrans("ACGT", "TGCA")
            for rn, qn, x, st, y in parsed["aligned"]:
                base = queries[qn][y]
                expected[rn][x] = ord(base if st == "+" else base.translate(comp))
            if rows != {k: v.decode() for k, v in expected.items()}:
                raise ValueError(f"{tag}: PAF and projection disagree")
        return parsed, rows

    def mafft(
        self,
        tag,
        seqs,
        *,
        inp=None,
        mafft_bin="mafft",
        limit=7200,
        env=None,
        memory_limit_bytes=None,
    ):
        inp = Path(inp) if inp is not None else fasta(self.out / f"{tag}.fa", seqs)
        path = self.command(
            tag,
            [
                mafft_bin,
                "--retree",
                2,
                "--maxiterate",
                0,
                "--thread",
                self.args.threads,
                inp,
            ],
            [inp],
            limit,
            env=env,
            memory_limit_bytes=memory_limit_bytes,
        )
        if path is None:
            return None
        rows = read(path)
        if (
            len(set(map(len, rows.values()))) != 1
            or {k: v.replace("-", "") for k, v in rows.items()} != seqs
        ):
            raise ValueError("MAFFT sequence conservation failure")
        return rows


def compatibility(run):
    from bench_tree import infer, matrices, rf
    from Bio import Phylo

    args = run.args
    script = args.cp / "sim/sim_cp.py"
    for name, h in [("low", 0.02), ("high", 0.10), ("rot", 0.10)]:
        dest = run.out / name
        cmd = [
            sys.executable,
            script,
            dest,
            "--n",
            args.taxa,
            "--height",
            h,
            "--seed",
            args.seeds[0],
        ]
        if name == "rot":
            cmd.append("--rotate")
        if args.quick:
            cmd.extend(["--lsc", 5300, "--ir", 1560, "--ssc", 1125])
        if not run.command("sim_" + name, cmd, [script]):
            continue
        prefix = dest / "native"
        if not run.command(
            name,
            [
                sys.executable,
                args.cp / "cp_tree.py",
                "-i",
                dest / "raw/*.fa",
                "-o",
                prefix,
                "--threads",
                args.threads,
            ],
            sorted((dest / "raw").glob("*.fa")),
            7200,
        ):
            continue
        truth = Phylo.read(dest / "truth.nwk", "newick")
        msa = read(dest / "native.msa.fa")
        dm = matrices(msa)
        tree = infer(sorted(msa), dm)
        if tree:
            Phylo.write(tree, dest / "inferred.nwk", "newick")
        table(
            run.out / "compat.tsv",
            "case height taxa width rf",
            [
                name,
                h,
                len(msa),
                len(next(iter(msa.values()))),
                rf(tree, truth) if tree else None,
            ],
        )


def real(run):
    args = run.args
    retry = None
    if args.retry_from:
        with (args.retry_from / "runs.tsv").open() as f:
            retry = {
                r["id"]
                for r in csv.DictReader(f, delimiter="\t")
                if r["status"] == "timeout"
            }
        if args.only:
            retry.intersection_update(args.only)
        if not retry:
            raise ValueError("no selected timeouts")
    data = args.data.resolve()
    fetch(data)
    shutil.copy(data / "inputs.json", run.out)
    spec = importlib.util.spec_from_file_location("prep", args.cp / "cp_prep.py")
    prep = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(prep)
    raw, single, features, masks = {}, {}, {}, {}
    names = ACCESSIONS[:3] if args.quick else ACCESSIONS
    if args.panel == "native":
        inputs = [data / f"{name}.fa" for name in names]
        for name, path in zip(names, inputs):
            fasta(run.out / f"raw.{name}.fa", {name: read(path)[name]})
        for mode in ["prep", "no_prep"]:
            run.command(
                mode,
                [
                    sys.executable,
                    args.cp / "cp_tree.py",
                    "-i",
                    run.out / "raw.*.fa",
                    "-o",
                    run.out / mode,
                    "--threads",
                    args.threads,
                    "--keep-work",
                    *(["--no-prep"] if mode == "no_prep" else []),
                ],
                sorted(run.out.glob("raw.*.fa")),
                7200,
            )
        return
    for name in names:
        rec = SeqIO.read(data / f"{name}.gb", "genbank")
        seq = raw[name] = str(rec.seq)
        features[name] = genes(rec)
        _, ir = prep.find_ir(seq)
        if not ir:
            raise ValueError(f"no IR {name}")
        a, b = sorted([ir["A"], ir["B"]])
        n = ir["length"]
        if b + n > len(seq):
            raise ValueError("panel assumes intact IR at origin")
        single[name] = seq[:b] + seq[b + n :]
        masks[name] = (a, b, n)
        table(
            run.out / "ir.tsv",
            "id kept_start removed_start length identity",
            [name, a, b, n, ir["identity"]],
        )
    for mode, seqs in [("single", single), ("raw", raw)]:
        paths = {
            name: fasta(run.out / f"{mode}.{name}.fa", {name: s})
            for name, s in seqs.items()
        }
        if mode == "single" and retry is None:
            run.mafft("real_mafft", seqs)

        def compare(pair, mode=mode, paths=paths, seqs=seqs):
            r, q = pair
            tag = f"{mode}.{r}.{q}"
            if retry is not None and tag not in retry:
                return
            if mode == "single" and retry is None:
                for exe in ["wga_cp", "wga3"]:
                    tool = args.cp / exe
                    out = run.command(
                        exe + "." + tag,
                        [tool, "-t", args.threads, "-f", 400, paths[r], paths[q]],
                        [paths[r], paths[q]],
                    )
                    if out:
                        spans = [
                            l.split("\t")
                            for l in out.read_text().splitlines()
                            if l and not l.startswith("#")
                        ]
                        covered = set()
                        for f in spans:
                            covered.update(range(int(f[7]), int(f[8])))
                        table(
                            run.out / "upstream.tsv",
                            "tool id blocks ref_span_fraction",
                            [exe, tag, len(spans), len(covered) / len(seqs[r])],
                        )
            result = run.pair(tag, paths[r], paths[q], mode == "raw")
            if result is None:
                return
            parsed, rows = result
            mapping = {x: (y, st) for _, _, x, st, y in parsed["aligned"]}
            if len(rows[r]) != len(seqs[r]) or len(mapping) != len(parsed["aligned"]):
                raise ValueError(tag)
            _a, b, n = masks[r]
            for label, mask in (
                [("all", False), ("oneIR", True)] if mode == "raw" else [("all", False)]
            ):
                vals = [
                    (x, y)
                    for i, (x, y) in enumerate(zip(seqs[r], rows[r]))
                    if x in "ACGT" and y in "ACGT" and not (mask and b <= i < b + n)
                ]
                table(
                    run.out / "pairs.tsv",
                    "mode ref qry mask blocks ambiguous callable coverage p",
                    [
                        mode,
                        r,
                        q,
                        label,
                        parsed["n_prim"],
                        parsed["n_ambig"],
                        len(vals),
                        len(vals) / (len(seqs[r]) - n * mask),
                        sum(x != y for x, y in vals) / len(vals) if vals else None,
                    ],
                )
            if mode == "raw":
                for entry in annotations(features[r], features[q], mapping):
                    table(
                        run.out / "genes.tsv",
                        "ref qry type gene status length correct wrong_strand start_error end_error",
                        [r, q, *entry],
                    )

        with ThreadPoolExecutor(args.jobs) as pool:
            list(pool.map(compare, itertools.permutations(names, 2)))
        if mode == "raw":

            def transform(task, paths=paths):
                name, shift, rev = task
                seq = raw[name]
                a, b, n = masks[name]
                s = seq[shift:] + seq[:shift]
                tag = f"transform.{name}.{shift}.{int(rev)}"
                if retry is not None and tag not in retry:
                    return
                qp = fasta(
                    run.out / f"{tag}.fa",
                    {"query": reverse_complement(s) if rev else s},
                )
                res = run.pair(tag, paths[name], qp, project=False)
                if res is None:
                    return
                counts = [[0, 0], [0, 0]]
                for _, _, x, st, y in res[0]["aligned"]:
                    ix = int(a <= x < a + n or b <= x < b + n)
                    counts[ix][0] += 1
                    counts[ix][1] += (
                        st == ("-" if rev else "+")
                        and (shift + (-1 - y if rev else y)) % len(seq) == x
                    )
                for label, (pred, tp), total in zip(
                    ["SC", "IR"], counts, [len(seq) - 2 * n, 2 * n]
                ):
                    table(
                        run.out / "transforms.tsv",
                        "id region tp pred total f1",
                        [tag, label, tp, pred, total, 2 * tp / (total + pred)],
                    )

            tasks = []
            for name, (a, b, n) in masks.items():
                tasks.append((name, 0, True))
                tasks.extend(
                    itertools.product(
                        [name], [a // 2, a + n // 2, a + n], [False, True]
                    )
                )
            with ThreadPoolExecutor(args.jobs) as pool:
                list(pool.map(transform, tasks))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "panel",
        choices=[
            "real",
            "native",
            "compat",
            "tree",
            "stress",
            "refine",
            "scale",
            "batch",
        ],
    )
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--data", type=Path, default=ROOT / "bench_runs/data")
    p.add_argument("--cp", type=Path)
    p.add_argument("--retry-from", type=Path)
    p.add_argument("--only", nargs="+")
    p.add_argument("--wga", type=Path, default=ROOT / "wga3")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--timeout", type=int, default=600)
    p.add_argument("--quick", action="store_true")
    p.add_argument("--taxa", type=int, default=20)
    p.add_argument("--seeds", type=int, nargs="+", default=[21001])
    p.add_argument("--heights", type=float, nargs="+", default=[0.02, 0.1])
    p.add_argument("--no-repeats", action="store_true")
    p.add_argument("--star-only", action="store_true", help="development tree: run only selected reference stars")
    p.add_argument("--references", nargs="+", help="star strategies: sp00, auto, random3 or explicit leaf IDs")
    p.add_argument("--resume", action="store_true", help="verify and resume an existing --star-only panel")
    p.add_argument("--sizes", type=int, nargs="+")
    p.add_argument("--counts", type=int, nargs="+")
    p.add_argument("--repeats", type=int)
    args = p.parse_args()
    args.wga = args.wga.resolve()
    if args.panel in ("real", "native", "compat") and not args.cp:
        p.error("--cp path to upstream wga/cp required")
    if args.cp:
        args.cp = args.cp.resolve()
    if (args.only and not args.retry_from) or (
        args.retry_from and args.panel != "real"
    ):
        p.error("--only requires real --retry-from")
    if (
        min(
            args.threads,
            args.jobs,
            args.timeout,
            args.repeats if args.repeats is not None else 1,
        )
        < 1
    ):
        p.error("positive thread, job, timeout and repeat counts required")
    if args.counts and min(args.counts) < 3:
        p.error("batch requires at least three samples")
    for group in [args.heights, args.seeds, args.sizes or [], args.counts or []]:
        if len(set(group)) != len(group) or any(
            x <= 0 or not math.isfinite(x) for x in group
        ):
            p.error("sizes, seeds and heights must be positive and unique")
    if args.taxa < 4:
        p.error("tree requires at least four leaves")
    if args.star_only:
        if args.panel != "tree":
            p.error("--star-only requires tree")
        from bench_star import run_panel

        args.references = args.references or ["sp00", "auto", "random3"]
        try:
            run_panel(args)
        except (ValueError, OSError, RuntimeError) as exc:
            p.error(str(exc))
        return
    if args.references or args.resume:
        p.error("--references and --resume require tree --star-only")
    run = Run(args)
    if args.panel == "compat":
        compatibility(run)
    elif args.panel in ("real", "native"):
        real(run)
    elif args.panel == "tree":
        from bench_tree import experiment

        for seed, height in itertools.product(args.seeds, args.heights):
            experiment(run, seed, height)
    else:
        from bench_stress import batch, scale, stress

        {"stress": stress, "refine": stress, "scale": scale, "batch": batch}[
            args.panel
        ](run)
    from bench_report import report

    report(run.out)
    if run.failed:
        sys.exit(f"Failed runs: {run.failed}")
    print("Completed", run.out)


if __name__ == "__main__":
    main()
