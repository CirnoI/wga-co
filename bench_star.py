"""Development-only reference stars: lock choices, run directed tasks, then score."""

import fcntl
import itertools
import json
import multiprocessing
import os
import re
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from Bio import Phylo

from bench_report import records, report, write
from bench_suite import (
    ROOT, RUN_FIELDS, Run, alignment_status, digest, fasta, pair_command, read, table,
)
from bench_tree import TreeScores, generate_tree
from bench_validation import DEV_SEEDS, canonical_digest
from wga_star import load_records, select_reference

SUCCESS = {"ok", "no_hits"}
RETRYABLE = {"interrupted", "corrupt", "exit_75", "exit_130", "exit_137", "exit_143"}


def random_references(seeds, taxa):
    rng = np.random.default_rng(1401)
    return {
        seed: tuple(f"sp{i:02d}" for i in rng.choice(taxa, 3, replace=False))
        for seed in sorted(seeds)
    }


def strategy_references(references, auto_ref, random_refs):
    selected = {}
    for ref in references:
        if ref == "auto":
            if auto_ref is None:
                raise ValueError("no finite automatic reference; specify --references sp00")
            selected["auto15"] = auto_ref
        elif ref == "random3":
            for i, name in enumerate(random_refs, 1):
                selected[f"random{i}"] = name
        else:
            selected["fixed" if ref == "sp00" else ref] = ref
    return selected


def _publish(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    tmp.replace(path)


def _select(raw):
    # Spawn, not fork: the selector receives no simulation state or site IDs.
    return select_reference(load_records(raw))


def _prepare(args, names, settings):
    out = args.out
    controls = random_references(args.seeds, args.taxa)
    selected, inputs = {}, {}
    with ProcessPoolExecutor(1, mp_context=multiprocessing.get_context("spawn")) as pool:
        for seed, height in itertools.product(sorted(args.seeds), sorted(args.heights)):
            label = f"s{seed}_h{height}"
            folder, truth = out / label, out / "truth" / label
            _, data = generate_tree(args, seed, height, folder, truth)
            raw = folder / "raw.fa"
            future = pool.submit(_select, raw)
            for name in names:
                fasta(folder / f"raw.{name}.fa", {name: data[name][0]})
            for path in itertools.chain(folder.iterdir(), truth.iterdir()):
                inputs[str(path.relative_to(out))] = digest(path)
            choice = future.result()
            selected[label] = strategy_references(args.references, choice.reference, controls[seed])
            for strategy, ref in sorted(selected[label].items()):
                candidates = sorted(names, key=choice.ranks.get) if strategy == "auto15" else [ref]
                for name in candidates:
                    table(
                        out / "choices.tsv",
                        "tree strategy id ref score rank selected valid_windows unique_kmers selection_s input_sha256",
                        [label, strategy, name, ref, choice.scores[name], choice.ranks[name],
                         int(name == ref), choice.valid_windows[name], choice.unique_kmers[name],
                         choice.elapsed_seconds, inputs[f"{label}/raw.fa"]],
                    )
    for name in ("choices.tsv", "config.json"):
        inputs[name] = digest(out / name)
    plan = {
        "settings": settings, "selected": selected, "inputs_sha256": inputs,
        "logical_tasks": sum(map(len, selected.values())) * (len(names) - 1),
        "physical_tasks": sum(len(set(refs.values())) for refs in selected.values()) * (len(names) - 1),
    }
    plan["integrity_sha256"] = canonical_digest(plan)
    _publish(out / "star_plan.json", plan)
    return plan


def _check_plan(out, settings):
    plan = json.loads((out / "star_plan.json").read_text())
    if plan.get("integrity_sha256") != canonical_digest(plan):
        raise ValueError("development plan integrity mismatch")
    if plan["settings"] != settings:
        raise ValueError("--resume requires the same panel, commands, engine and scripts")
    for name, expected in plan["inputs_sha256"].items():
        if digest(out / name) != expected:
            raise ValueError(f"input digest mismatch: {name}")
    return plan


@dataclass(frozen=True)
class Task:
    tree: str
    ref: str
    qry: str
    ref_sha: str
    qry_sha: str
    execution_sha: str
    mode: str = "raw"

    @property
    def tag(self):
        return f"{self.tree}.{self.mode}.{self.ref}.{self.qry}"

    @property
    def key(self):
        return canonical_digest(vars(self))


def _tasks(plan, names):
    hashes = plan["inputs_sha256"]
    execution = canonical_digest(plan["settings"]["execution"])
    # One queue across trees, most divergent first. A logical method never enters the cache key.
    for label in sorted(plan["selected"], key=lambda t: (-float(t.split("_h")[1]), t)):
        for ref in sorted(set(plan["selected"][label].values())):
            for qry in names:
                if qry != ref:
                    yield Task(label, ref, qry, hashes[f"{label}/raw.{ref}.fa"],
                               hashes[f"{label}/raw.{qry}.fa"], execution)


def _one(path):
    row, = records(path)
    return row


def _output_digest(directory, tag):
    files = [directory / "manifest.tsv", directory / "runs.tsv"]
    files.extend(directory / "logs" / f"{tag}.{ext}" for ext in ("out", "msa", "err"))
    return canonical_digest({p.name: digest(p) for p in files})


def _attempt(args, task, number):
    tag, key = task.tag, task.key
    directory = args.out / "tasks" / key / str(number)
    marker = directory / "result.json"
    r, q = (args.out / task.tree / f"{task.mode}.{name}.fa" for name in (task.ref, task.qry))
    paf, msa, err = (directory / "logs" / f"{tag}.{ext}" for ext in ("out", "msa", "err"))
    cmd = list(map(str, pair_command(args.wga, r, q, True, args.threads, (), msa)))
    inputs = {str(r): task.ref_sha, str(q): task.qry_sha}
    row = dict(id=tag, key=key, attempt=number, command=json.dumps(cmd),
               inputs_sha256=json.dumps(inputs), status="interrupted")
    fresh = not directory.exists()
    if fresh:
        run = Run(args, task_dir=directory)
        result = run.pair(tag, r, q)
        status = _one(directory / "runs.tsv")["status"]
        if result is None and status in SUCCESS:
            status = "validation_error"
        # The atomic receipt, not the presence of a PAF, commits one attempt.
        receipt = {"key": key, "status": status}
        if result is not None:
            receipt["output_sha256"] = _output_digest(directory, tag)
        _publish(marker, receipt)
    elif not marker.is_file():
        return row, None

    try:
        if not fresh:
            receipt = json.loads(marker.read_text())
        manifest = _one(directory / "manifest.tsv")
        telemetry = _one(directory / "runs.tsv")
        if (receipt["key"] != key or manifest["id"] != tag or telemetry["id"] != tag
                or json.loads(manifest["command"]) != cmd or json.loads(manifest["inputs_sha256"]) != inputs):
            raise ValueError("wrong task key, command or inputs")
        row.update(telemetry)
        status = row["status"] = receipt["status"]
        if status not in SUCCESS:
            if status == "validation_error":
                row["reason"] = _one(directory / "errors.tsv")["reason"]
            return row, None
        if status != telemetry["status"] or telemetry["replayFail"] != "0":
            raise ValueError("run status or CIGAR replay failure")
        row["output_sha256"] = receipt["output_sha256"]
        if not fresh:
            if _output_digest(directory, tag) != receipt["output_sha256"]:
                raise ValueError("output digest mismatch")
            log = err.read_text(errors="replace")
            stats = dict(re.findall(r"\b(\w+)=(\d+)\b", log))
            if alignment_status(log, paf, stats) != status or stats["blocks"] != telemetry["blocks"]:
                raise ValueError("cached block count or status mismatch")
            result = Run.validate_pair(paf, msa, r, q, tag, True)
        if result[0]["n_prim"] != int(telemetry["blocks"]):
            raise ValueError("primary count differs from emitted blocks")
    except (ValueError, KeyError, IndexError, OSError, AssertionError) as exc:
        row.update(status="corrupt", reason=str(exc))
        return row, None

    # Hold only a signed, one-based query coordinate per column until scoring.
    parsed, projected = result
    sequence = projected[task.ref]
    coords = np.zeros(len(sequence), dtype=np.int32)
    for _, _, x, strand, y in parsed["aligned"]:
        coords[x] = y + 1 if strand == "+" else -1 - y
    return row, (sequence, coords)


def _run_task(args, task):
    attempts = []
    for number in (1, 2):
        row, alignment = _attempt(args, task, number)
        attempts.append(row)
        if row["status"] not in RETRYABLE:
            break
    if len(attempts) == 1 and (args.out / "tasks" / task.key / "2").exists():
        raise ValueError(f"{task.tag}: unexpected duplicate attempt")
    return attempts, alignment


def _manifest(out, plan, history):
    attempts = [row for task in sorted(history, key=lambda t: t.tag) for row in history[task]]
    final = [history[t][-1] for t in sorted(history, key=lambda t: t.tag)]
    fields = "id key command status attempt wall_s cpu_s maxrss_kib output_sha256 reason"
    for name, header, rows in (("attempts", fields, attempts), ("runs", RUN_FIELDS, final),
                               ("manifest", "id command inputs_sha256", final)):
        write(out / f"{name}.tsv", header, ([r.get(k) for k in header.split()] for r in rows))
    logical = []
    for task in sorted(history, key=lambda t: t.tag):
        row = history[task][-1]
        for strategy, ref in sorted(plan["selected"][task.tree].items()):
            if task.ref == ref:
                logical.append([task.tree, strategy, ref, task.qry, *(row.get(k) for k in fields.split())])
    if len(final) != plan["physical_tasks"] or len(logical) != plan["logical_tasks"]:
        raise ValueError("incomplete development task manifest")
    write(out / "tasks.tsv", "tree strategy ref qry " + fields, logical)
    failed = [r["id"] for r in final if r["status"] not in SUCCESS]
    if failed:
        raise RuntimeError(f"{len(failed)} failed tasks; see attempts.tsv (first: {failed[0]})")


def _score(out, plan, alignments):
    version = plan["settings"]["execution"]["engine_sha256"]
    # Never append to a partially written score table on resume.
    with TemporaryDirectory(dir=out) as tmp:
        stage = Path(tmp)
        for label, strategies in sorted(plan["selected"].items()):
            folder, truth = out / label, out / "truth" / label
            seqs = read(folder / "raw.fa")
            tree = Phylo.read(truth / "truth.nwk", "newick")
            with np.load(truth / "sites.npz") as archive:
                sites = {name: archive[name] for name in seqs}
            scores = TreeScores(stage, folder, tree, seqs, sites, version)
            for ref in sorted(set(strategies.values())):
                msa, homologs = {ref: seqs[ref]}, {ref: sites[ref]}
                forward = {ref: np.ones(len(seqs[ref]), dtype=bool)}
                for qry in sorted(set(seqs) - {ref}):
                    msa[qry], coords = alignments.pop((label, ref, qry))
                    mask = coords != 0
                    mapped = np.zeros_like(sites[ref])
                    mapped[mask] = sites[qry][np.abs(coords[mask]) - 1]
                    homologs[qry], forward[qry] = mapped, coords > 0
                methods = sorted(k for k, v in strategies.items() if v == ref)
                scores.star("raw", ref, msa, homologs, forward, scores.project(ref), methods)
        for path in stage.iterdir():
            path.replace(out / path.name)
    report(out)


def _settings(args):
    return {
        "seeds": sorted(args.seeds), "heights": sorted(args.heights), "taxa": args.taxa,
        "quick": args.quick, "no_repeats": args.no_repeats, "references": sorted(args.references),
        "jobs": args.jobs, "selector_sha256": digest(ROOT / "wga_star.py"),
        "scorer_sha256": {name: digest(ROOT / name) for name in
                          ("bench_tree.py", "bench_report.py", "bench_validation.py")},
        "execution": {
            "engine": str(args.wga), "engine_sha256": digest(args.wga),
            "scripts": {name: digest(ROOT / name) for name in
                        ("bench_suite.py", "bench_star.py", "bench_strict.py", "bench_organelle.py")},
            "threads": args.threads, "timeout": args.timeout, "circular": True, "project": True,
        },
    }


def run_panel(args):
    if not set(args.seeds).issubset(DEV_SEEDS):
        raise ValueError("--star-only is limited to development seeds 21001-21003")
    if args.jobs > 4 or args.jobs * args.threads > min(16, len(os.sched_getaffinity(0))):
        raise ValueError("development panel exceeds available CPUs or the 4-slot / 16-thread budget")
    names = [f"sp{i:02d}" for i in range(args.taxa)]
    if len(set(args.references)) != len(args.references) or set(args.references) - {*names, "auto", "random3"}:
        raise ValueError("--references requires unique leaf IDs, auto or random3")
    args.out = out = args.out.resolve()
    settings = _settings(args)
    if not args.resume:
        Run(args)
    with (out / "config.json").open() as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        plan = _check_plan(out, settings) if args.resume else _prepare(args, names, settings)
        print(f"{plan['logical_tasks']} logical / {plan['physical_tasks']} physical tasks", flush=True)
        (out / "verification.json").unlink(missing_ok=True)
        history, alignments = {}, {}
        tasks = list(_tasks(plan, names))
        pool = ThreadPoolExecutor(args.jobs)
        try:
            for task, (attempts, alignment) in zip(tasks, pool.map(lambda t: _run_task(args, t), tasks)):
                history[task] = attempts
                if alignment is not None:
                    alignments[task.tree, task.ref, task.qry] = alignment
        finally:
            pool.shutdown(cancel_futures=True)
        _manifest(out, plan, history)
        if _check_plan(out, _settings(args)) != plan:
            raise ValueError("development plan changed during execution")
        _score(out, plan, alignments)
        incomplete = sum(row["status"] != "ok" for row in records(out / "per_tree.tsv"))
        _publish(out / "verification.json", {
            "plan_sha256": plan["integrity_sha256"], "physical_tasks": len(history),
            "attempts": sum(map(len, history.values())), "incomplete_stars": incomplete,
            "sha256": {p.name: digest(p) for p in sorted(out.glob("*.tsv"))},
        })
        if incomplete:
            raise RuntimeError(f"{incomplete} incomplete stars; see per_tree.tsv")
        print("Completed", out)
