"""Blind-isolated v2 validation runner, task deduplication, recovery, and unblinding."""

import fcntl
import itertools
import json
import multiprocessing
import os
import re
import shutil
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory
from threading import Lock
from types import SimpleNamespace

import numpy as np
from Bio import Phylo

from bench_report import _dev_summary, records, write
from bench_suite import (
    ROOT,
    RUN_FIELDS,
    Run,
    alignment_status,
    digest,
    fasta,
    pair_command,
    read,
    table,
)
from bench_tree import (
    TreeScores,
    distance,
    expected_alignment_strand,
    generate_tree,
    matrices,
    representation,
    score_projected_pairs,
)
from wga_star import load_records, select_reference

SUCCESS = {"ok", "no_hits"}
RETRYABLE = {"interrupted", "corrupt", "exit_75", "exit_130", "exit_137", "exit_143"}
BLAS_ENV_KEYS = (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
)


def _canonical_digest(obj):
    from bench_validation import canonical_digest

    return canonical_digest(obj)


def _publish(path, data):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    tmp.replace(path)


def _select_from_raw(raw_path):
    """Spawned worker: receives ONLY the raw FASTA path, never truth files."""
    return select_reference(load_records(raw_path), reference="auto", circular=True)


def _one(path):
    row, = records(path)
    return row


def _child_env(execution):
    env = dict(os.environ)
    threads = str(execution.get("blas_threads", 1))
    for key in BLAS_ENV_KEYS:
        env[key] = threads
    return env


def _task_bounds(design):
    """Exact logical task count and tight pre-selection physical task bounds."""
    seeds = sorted(design["seeds"])
    heights = sorted(design["heights"])
    n_heights = len(heights)
    taxa = design["taxa"]
    names = [f"sp{i:02d}" for i in range(taxa)]
    star_len = taxa - 1
    pair_count = taxa * (taxa - 1) // 2
    fixed_ref = design["fixed_reference"]
    strategies = list(design["strategies"])
    include_direct = bool(design.get("include_direct", True))
    include_transforms = bool(design.get("include_transforms", True))
    transform_modes = list(design.get("transform_modes", ["rot", "rc", "both"])) if include_transforms else []
    transform_strategies = list(design.get("transform_strategies", ["fixed", "auto15"])) if include_transforms else []
    include_single = bool(design.get("include_single_copy", True))
    include_mafft = bool(design.get("include_mafft", True))
    rand_table = {int(k): tuple(v) for k, v in design.get("random_references", {}).items()}

    logical_star_strategies = []
    for s in strategies:
        if s == "random3":
            logical_star_strategies.extend(["random1", "random2", "random3"])
        else:
            logical_star_strategies.append(s)

    logical_wga_per_tree = (
        (pair_count if include_direct else 0)
        + len(logical_star_strategies) * star_len
        + len(transform_modes) * len(transform_strategies) * star_len
        + (star_len if include_single else 0)
    )
    logical_mafft_per_tree = 1 if include_mafft else 0
    total_trees = len(seeds) * n_heights

    phys_wga_min = 0
    phys_wga_max = 0
    fixed_idx = names.index(fixed_ref)
    for seed in seeds:
        known_refs = set()
        if "fixed" in strategies:
            known_refs.add(fixed_ref)
        if "random3" in strategies:
            known_refs.update(rand_table[seed])

        # Raw physical tasks for known refs + D.
        if include_direct:
            base_raw = pair_count + sum(names.index(r) for r in known_refs)
        else:
            base_raw = len(known_refs) * star_len

        if "auto15" in strategies:
            if known_refs:
                auto_extra_min = 0
            else:
                auto_extra_min = 0 if include_direct else star_len
            unused = [names.index(name) for name in names if name not in known_refs]
            if not unused:
                auto_extra_max = 0
            elif include_direct:
                auto_extra_max = max(unused)
            else:
                auto_extra_max = star_len
        else:
            auto_extra_min = auto_extra_max = 0

        # Transform physical tasks: fixed and auto15 deduplicate when auto15 == fixed_ref.
        if include_transforms and transform_modes:
            has_fixed_t = "fixed" in transform_strategies
            has_auto_t = "auto15" in transform_strategies
            base_t = len(transform_modes) * star_len if (has_fixed_t or has_auto_t) else 0
            if has_fixed_t and has_auto_t:
                t_min = base_t
                t_max = 2 * base_t
            else:
                t_min = t_max = base_t
        else:
            t_min = t_max = 0

        single_wga = star_len if include_single else 0
        phys_wga_min += n_heights * (base_raw + auto_extra_min + t_min + single_wga)
        phys_wga_max += n_heights * (base_raw + auto_extra_max + t_max + single_wga)

    return {
        "trees": total_trees,
        "logical_wga_tasks": logical_wga_per_tree * total_trees,
        "logical_mafft_tasks": logical_mafft_per_tree * total_trees,
        "physical_wga_min": phys_wga_min,
        "physical_wga_max": phys_wga_max,
        "physical_mafft_tasks": logical_mafft_per_tree * total_trees,
        "fixed_reference_index": fixed_idx,
    }


@dataclass(frozen=True)
class PhysicalTask:
    kind: str  # "wga" or "mafft"
    tree: str
    mode: str  # "raw", "rot", "rc", "both", "single", "mafft"
    ref: str
    qry: str
    ref_file: str
    qry_file: str
    circular: bool
    ref_sha: str
    qry_sha: str
    execution_sha: str

    @property
    def tag(self):
        if self.kind == "mafft":
            return f"{self.tree}.mafft"
        return f"{self.tree}.{self.mode}.{self.ref}.{self.qry}"

    @property
    def key(self):
        return _canonical_digest(vars(self))

    @property
    def height(self):
        return float(self.tree.rsplit("_h", 1)[-1])


def _prepare_blind_inputs(out, config):
    """Generate FASTA/truth in separate directories, run isolated selector, lock run_plan.json."""
    design = config["design"]
    names = [f"sp{i:02d}" for i in range(design["taxa"])]
    fixed_ref = design["fixed_reference"]
    strategies = list(design["strategies"])
    include_transforms = bool(design.get("include_transforms", True))
    transform_modes = list(design.get("transform_modes", ["rot", "rc", "both"])) if include_transforms else []
    include_single = bool(design.get("include_single_copy", True))
    include_mafft = bool(design.get("include_mafft", True))
    rand_table = {int(k): tuple(v) for k, v in design.get("random_references", {}).items()}

    gen_args = SimpleNamespace(
        taxa=design["taxa"],
        quick=design["quick"],
        no_repeats=design["no_repeats"],
    )
    inputs_root = out / "inputs"
    truth_root = out / "truth"
    inputs_root.mkdir(parents=True, exist_ok=True)
    truth_root.mkdir(parents=True, exist_ok=True)

    selected = {}
    input_digests = {}
    with ProcessPoolExecutor(1, mp_context=multiprocessing.get_context("spawn")) as pool:
        for seed, height in itertools.product(sorted(design["seeds"]), sorted(design["heights"])):
            label = f"s{seed}_h{height:g}"
            folder = inputs_root / label
            truth = truth_root / label
            _, data = generate_tree(gen_args, seed, height, folder, truth)
            raw_path = folder / "raw.fa"
            future = pool.submit(_select_from_raw, raw_path) if "auto15" in strategies else None

            for name in names:
                fasta(folder / f"raw.{name}.fa", {name: data[name][0]})
            for mode in transform_modes:
                for name in names:
                    seq_t, _ = representation(*data[name], mode)
                    fasta(folder / f"{mode}.{name}.fa", {name: seq_t})
            if include_single or include_mafft:
                unique = {name: s[: int((x > 0).sum())] for name, (s, x, _) in data.items()}
                if include_single:
                    for name, seq in unique.items():
                        fasta(folder / f"single.{name}.fa", {name: seq})
                if include_mafft:
                    fasta(folder / "single.fa", unique)

            for path in sorted(folder.iterdir()):
                if path.is_file():
                    input_digests[str(path.relative_to(out))] = digest(path)

            choice = future.result() if future is not None else None
            if "auto15" in strategies and (choice is None or choice.reference is None):
                raise ValueError(f"{label}: automatic 15-mer selection has no finite candidate")

            tree_strategies = {}
            for s in strategies:
                if s == "fixed":
                    tree_strategies["fixed"] = fixed_ref
                elif s == "auto15":
                    tree_strategies["auto15"] = choice.reference
                elif s == "random3":
                    for i, rname in enumerate(rand_table[seed], 1):
                        tree_strategies[f"random{i}"] = rname
                else:
                    tree_strategies[s] = s
            selected[label] = tree_strategies

            raw_sha = input_digests[f"inputs/{label}/raw.fa"]
            for strategy, ref in sorted(tree_strategies.items()):
                if strategy == "auto15":
                    candidates = sorted(names, key=choice.ranks.get)
                else:
                    candidates = [ref]
                for name in candidates:
                    table(
                        out / "choices.tsv",
                        "tree strategy id ref score rank selected valid_windows unique_kmers selection_s input_sha256",
                        [
                            label,
                            strategy,
                            name,
                            ref,
                            choice.scores[name] if choice is not None else "NA",
                            choice.ranks[name] if choice is not None else "NA",
                            int(name == ref),
                            choice.valid_windows[name] if choice is not None else "NA",
                            choice.unique_kmers[name] if choice is not None else "NA",
                            choice.elapsed_seconds if choice is not None else 0.0,
                            raw_sha,
                        ],
                    )

    input_digests["choices.tsv"] = digest(out / "choices.tsv")
    input_digests["frozen_plan.json"] = digest(out / "frozen_plan.json")
    physical, logical = _build_task_graph(config, selected, input_digests)
    run_plan = {
        "format": "wga-co-v2-run-plan",
        "frozen_plan_integrity_sha256": config["integrity_sha256"],
        "selected": selected,
        "inputs_sha256": input_digests,
        "logical_tasks": len(logical),
        "physical_tasks": len(physical),
        "physical_wga_tasks": sum(t.kind == "wga" for t in physical),
        "physical_mafft_tasks": sum(t.kind == "mafft" for t in physical),
    }
    run_plan["integrity_sha256"] = _canonical_digest(run_plan)
    _publish(out / "run_plan.json", run_plan)
    return run_plan


def _execution_digests(config):
    execution = config["execution"]
    wga_exec = {
        "kind": "wga",
        "wga_sha256": config["wga"]["sha256"],
        "extra_args": list(config["wga"].get("extra_args", [])),
        "threads": execution["threads_per_alignment"],
        "timeout": execution["wga_timeout_s"],
        "scripts": {
            k: config["source_sha256"][k]
            for k in ("bench_suite.py", "bench_frozen_v2.py", "bench_strict.py", "bench_organelle.py")
            if k in config["source_sha256"]
        },
    }
    mafft_exec = {
        "kind": "mafft",
        "mafft": config.get("mafft", {}),
        "threads": execution["threads_per_alignment"],
        "timeout": execution["mafft_timeout_s"],
        "scripts": {
            k: config["source_sha256"][k]
            for k in ("bench_suite.py", "bench_frozen_v2.py")
            if k in config["source_sha256"]
        },
    }
    return _canonical_digest(wga_exec), _canonical_digest(mafft_exec)


def _build_task_graph(config, selected, hashes):
    """Return (ordered unique PhysicalTasks, LogicalTask tuples)."""
    design = config["design"]
    names = [f"sp{i:02d}" for i in range(design["taxa"])]
    fixed_ref = design["fixed_reference"]
    include_direct = bool(design.get("include_direct", True))
    include_transforms = bool(design.get("include_transforms", True))
    transform_modes = list(design.get("transform_modes", ["rot", "rc", "both"])) if include_transforms else []
    transform_strategies = list(design.get("transform_strategies", ["fixed", "auto15"])) if include_transforms else []
    include_single = bool(design.get("include_single_copy", True))
    include_mafft = bool(design.get("include_mafft", True))
    wga_exec_sha, mafft_exec_sha = _execution_digests(config)

    by_key = {}
    logical = []

    def register(logical_role, task):
        by_key.setdefault(task.key, task)
        logical.append((task.tree, logical_role, task.mode, task.ref, task.qry, task.key))

    def wga_task(tree, mode, ref, qry, ref_name, qry_name, circular):
        ref_rel = f"inputs/{tree}/{ref_name}"
        qry_rel = f"inputs/{tree}/{qry_name}"
        return PhysicalTask(
            kind="wga",
            tree=tree,
            mode=mode,
            ref=ref,
            qry=qry,
            ref_file=ref_rel,
            qry_file=qry_rel,
            circular=circular,
            ref_sha=hashes[ref_rel],
            qry_sha=hashes[qry_rel],
            execution_sha=wga_exec_sha,
        )

    for tree in sorted(selected, key=lambda t: (-float(t.rsplit("_h", 1)[-1]), t)):
        strategies = selected[tree]
        if include_mafft:
            single_rel = f"inputs/{tree}/single.fa"
            register(
                "single_mafft",
                PhysicalTask(
                    kind="mafft",
                    tree=tree,
                    mode="mafft",
                    ref="ALL",
                    qry="ALL",
                    ref_file=single_rel,
                    qry_file="",
                    circular=False,
                    ref_sha=hashes[single_rel],
                    qry_sha="",
                    execution_sha=mafft_exec_sha,
                ),
            )
        if include_direct:
            for a, b in itertools.combinations(names, 2):
                register("direct", wga_task(tree, "raw", a, b, f"raw.{a}.fa", f"raw.{b}.fa", True))
        for strategy, ref in sorted(strategies.items()):
            for qry in names:
                if qry != ref:
                    register(
                        f"star_{strategy}",
                        wga_task(tree, "raw", ref, qry, f"raw.{ref}.fa", f"raw.{qry}.fa", True),
                    )
        for mode in transform_modes:
            for strategy in transform_strategies:
                if strategy not in strategies:
                    continue
                ref = strategies[strategy]
                for qry in names:
                    if qry != ref:
                        # Reference row stays fixed untransformed; query is transformed.
                        register(
                            f"transform_{strategy}_{mode}",
                            wga_task(
                                tree, mode, ref, qry, f"raw.{ref}.fa", f"{mode}.{qry}.fa", True
                            ),
                        )
        if include_single:
            for qry in names:
                if qry != fixed_ref:
                    register(
                        "single_wga",
                        wga_task(
                            tree,
                            "single",
                            fixed_ref,
                            qry,
                            f"single.{fixed_ref}.fa",
                            f"single.{qry}.fa",
                            False,
                        ),
                    )

    # Longest-first queue across trees: MAFFT (highest height first), then WGA (highest height first).
    priority_mode = {"mafft": 0, "raw": 1, "rot": 2, "rc": 3, "both": 4, "single": 5}
    ordered = sorted(
        by_key.values(),
        key=lambda t: (0 if t.kind == "mafft" else 1, -t.height, priority_mode.get(t.mode, 9), t.tag),
    )
    return ordered, logical


def _check_run_plan(out, config):
    plan = json.loads((out / "run_plan.json").read_text())
    if plan.get("format") != "wga-co-v2-run-plan":
        raise ValueError("unsupported run_plan.json format")
    if plan.get("integrity_sha256") != _canonical_digest(plan):
        raise ValueError("run_plan.json integrity hash mismatch")
    if plan.get("frozen_plan_integrity_sha256") != config["integrity_sha256"]:
        raise ValueError("run_plan.json does not match frozen plan")
    for rel, expected in plan["inputs_sha256"].items():
        path = out / rel
        if not path.is_file() or digest(path) != expected:
            raise ValueError(f"blind input digest mismatch: {rel}")
    return plan


def _output_digest_wga(directory, tag):
    files = [directory / "manifest.tsv", directory / "runs.tsv"]
    files.extend(directory / "logs" / f"{tag}.{ext}" for ext in ("out", "msa", "err"))
    return _canonical_digest({p.name: digest(p) for p in files})


def _output_digest_mafft(directory, tag):
    files = [directory / "manifest.tsv", directory / "runs.tsv"]
    files.extend(directory / "logs" / f"{tag}.{ext}" for ext in ("out", "err"))
    return _canonical_digest({p.name: digest(p) for p in files})


def _run_args_for_config(out, config):
    execution = config["execution"]
    return SimpleNamespace(
        out=out,
        cp=None,
        wga=Path(config["wga"]["path"]),
        threads=execution["threads_per_alignment"],
        jobs=execution["jobs"],
        timeout=execution["wga_timeout_s"],
    )


def _attempt_wga(out, config, task, number, env, mem_bytes):
    tag, key = task.tag, task.key
    directory = out / "tasks" / key / str(number)
    marker = directory / "result.json"
    r, q = out / task.ref_file, out / task.qry_file
    paf, msa, err = (directory / "logs" / f"{tag}.{ext}" for ext in ("out", "msa", "err"))
    extra = tuple(config["wga"].get("extra_args", ()))
    threads = config["execution"]["threads_per_alignment"]
    cmd = list(map(str, pair_command(config["wga"]["path"], r, q, task.circular, threads, extra, msa)))
    inputs = {str(r): task.ref_sha, str(q): task.qry_sha}
    row = dict(
        id=tag,
        key=key,
        kind="wga",
        command=json.dumps(cmd),
        inputs_sha256=json.dumps(inputs),
        attempt=number,
        status="interrupted",
    )
    fresh = not directory.exists()
    if fresh:
        run = Run(_run_args_for_config(out, config), task_dir=directory)
        result = run.pair(
            tag,
            r,
            q,
            circular=task.circular,
            threads=threads,
            extra=extra,
            project=True,
            env=env,
            memory_limit_bytes=mem_bytes,
        )
        status = _one(directory / "runs.tsv")["status"]
        if result is None and status in SUCCESS:
            status = "validation_error"
        receipt = {"key": key, "kind": "wga", "status": status}
        if result is not None:
            receipt["output_sha256"] = _output_digest_wga(directory, tag)
        _publish(marker, receipt)
    elif not marker.is_file():
        return row, None

    try:
        if not fresh:
            receipt = json.loads(marker.read_text())
        manifest = _one(directory / "manifest.tsv")
        telemetry = _one(directory / "runs.tsv")
        if (
            receipt.get("key") != key
            or receipt.get("kind") != "wga"
            or manifest["id"] != tag
            or telemetry["id"] != tag
            or json.loads(manifest["command"]) != cmd
            or json.loads(manifest["inputs_sha256"]) != inputs
        ):
            raise ValueError("wrong task key, command or inputs")
        row.update(telemetry)
        status = row["status"] = receipt["status"]
        if status not in SUCCESS:
            if status == "validation_error" and (directory / "errors.tsv").is_file():
                row["reason"] = _one(directory / "errors.tsv")["reason"]
            return row, None
        if status != telemetry["status"] or telemetry["replayFail"] != "0":
            raise ValueError("run status or CIGAR replay failure")
        row["output_sha256"] = receipt["output_sha256"]
        if not fresh:
            if _output_digest_wga(directory, tag) != receipt["output_sha256"]:
                raise ValueError("output digest mismatch")
            log = err.read_text(errors="replace")
            stats = dict(re.findall(r"\b(\w+)=(\d+)\b", log))
            if alignment_status(log, paf, stats) != status or stats["blocks"] != telemetry["blocks"]:
                raise ValueError("cached block count or status mismatch")
            result = Run.validate_pair(paf, msa, r, q, tag, task.circular)
        if result[0]["n_prim"] != int(telemetry["blocks"]):
            raise ValueError("primary count differs from emitted blocks")
    except (ValueError, KeyError, IndexError, OSError, AssertionError) as exc:
        row.update(status="corrupt", reason=str(exc))
        return row, None

    parsed, projected = result
    sequence = projected[task.ref]
    coords = np.zeros(len(sequence), dtype=np.int32)
    for _, _, x, strand, y in parsed["aligned"]:
        coords[x] = y + 1 if strand == "+" else -1 - y
    return row, (sequence, coords)


def _attempt_mafft(out, config, task, number, env, mem_bytes):
    tag, key = task.tag, task.key
    directory = out / "tasks" / key / str(number)
    marker = directory / "result.json"
    inp = out / task.ref_file
    out_fa = directory / "logs" / f"{tag}.out"
    mafft_bin = config["mafft"]["path"]
    threads = config["execution"]["threads_per_alignment"]
    limit = config["execution"]["mafft_timeout_s"]
    cmd = [
        str(mafft_bin),
        "--retree",
        "2",
        "--maxiterate",
        "0",
        "--thread",
        str(threads),
        str(inp),
    ]
    inputs = {str(inp): task.ref_sha}
    row = dict(
        id=tag,
        key=key,
        kind="mafft",
        command=json.dumps(cmd),
        inputs_sha256=json.dumps(inputs),
        attempt=number,
        status="interrupted",
    )
    seqs = read(inp)
    fresh = not directory.exists()
    if fresh:
        run = Run(_run_args_for_config(out, config), task_dir=directory)
        rows = None
        try:
            rows = run.mafft(
                tag,
                seqs,
                inp=inp,
                mafft_bin=mafft_bin,
                limit=limit,
                env=env,
                memory_limit_bytes=mem_bytes,
            )
        except (ValueError, OSError) as exc:
            table(directory / "errors.tsv", "id reason", [tag, str(exc)])
            rows = None
        status = _one(directory / "runs.tsv")["status"]
        if rows is None and status in SUCCESS:
            status = "validation_error"
        receipt = {"key": key, "kind": "mafft", "status": status}
        if rows is not None:
            receipt["output_sha256"] = _output_digest_mafft(directory, tag)
        _publish(marker, receipt)
    elif not marker.is_file():
        return row, None

    try:
        if not fresh:
            receipt = json.loads(marker.read_text())
        manifest = _one(directory / "manifest.tsv")
        telemetry = _one(directory / "runs.tsv")
        if (
            receipt.get("key") != key
            or receipt.get("kind") != "mafft"
            or manifest["id"] != tag
            or telemetry["id"] != tag
            or json.loads(manifest["command"]) != cmd
            or json.loads(manifest["inputs_sha256"]) != inputs
        ):
            raise ValueError("wrong MAFFT task key, command or inputs")
        row.update(telemetry)
        status = row["status"] = receipt["status"]
        if status not in SUCCESS:
            if status == "validation_error" and (directory / "errors.tsv").is_file():
                row["reason"] = _one(directory / "errors.tsv")["reason"]
            return row, None
        if status != telemetry["status"]:
            raise ValueError("MAFFT status mismatch")
        row["output_sha256"] = receipt["output_sha256"]
        if not fresh:
            if _output_digest_mafft(directory, tag) != receipt["output_sha256"]:
                raise ValueError("MAFFT output digest mismatch")
            rows = read(out_fa)
            if (
                len(set(map(len, rows.values()))) != 1
                or {k: v.replace("-", "") for k, v in rows.items()} != seqs
            ):
                raise ValueError("cached MAFFT sequence conservation failure")
    except (ValueError, KeyError, IndexError, OSError, AssertionError) as exc:
        row.update(status="corrupt", reason=str(exc))
        return row, None
    return row, rows


def _run_physical_task(out, config, task, env, mem_bytes):
    max_attempts = int(config["execution"].get("retry_max_attempts", 2))
    retry_on_timeout = bool(config["execution"].get("retry_on_timeout", False))
    attempts = []
    payload = None
    for number in range(1, max_attempts + 1):
        if task.kind == "mafft":
            row, payload = _attempt_mafft(out, config, task, number, env, mem_bytes)
        else:
            row, payload = _attempt_wga(out, config, task, number, env, mem_bytes)
        attempts.append(row)
        status = row["status"]
        if status == "timeout" and not retry_on_timeout:
            break
        if status not in RETRYABLE and not (status == "timeout" and retry_on_timeout):
            break
    if len(attempts) < max_attempts and (out / "tasks" / task.key / str(len(attempts) + 1)).exists():
        raise ValueError(f"{task.tag}: unexpected duplicate attempt directory")
    return attempts, payload


def _write_blind_manifests(out, run_plan, logical, history):
    ordered_tasks = sorted(history, key=lambda t: t.tag)
    attempts = [row for task in ordered_tasks for row in history[task]]
    final = [history[t][-1] for t in ordered_tasks]
    fields = "id key kind command status attempt wall_s cpu_s maxrss_kib output_sha256 reason"
    write(out / "attempts.tsv", fields, ([r.get(k) for k in fields.split()] for r in attempts))
    write(out / "runs.tsv", RUN_FIELDS, ([r.get(k) for k in RUN_FIELDS.split()] for r in final))
    write(
        out / "manifest.tsv",
        "id command inputs_sha256",
        ([r.get(k) for k in ("id", "command", "inputs_sha256")] for r in final),
    )

    by_key = {task.key: history[task][-1] for task in ordered_tasks}
    logical_rows = []
    for tree, role, mode, ref, qry, key in logical:
        row = by_key[key]
        logical_rows.append([tree, role, mode, ref, qry, *(row.get(k) for k in fields.split())])
    if len(final) != run_plan["physical_tasks"] or len(logical_rows) != run_plan["logical_tasks"]:
        raise ValueError("incomplete v2 task manifest")
    write(out / "tasks.tsv", "tree role mode ref qry " + fields, logical_rows)

    failed = [r for r in final if r["status"] not in SUCCESS]
    if failed:
        write(
            out / "incomplete.tsv",
            "id key kind status attempt reason",
            ([r.get(k) for k in ("id", "key", "kind", "status", "attempt", "reason")] for r in failed),
        )
        raise RuntimeError(
            f"{len(failed)} failed tasks before unblinding; see incomplete.tsv and attempts.tsv "
            f"(first: {failed[0]['id']}={failed[0]['status']})"
        )
    (out / "incomplete.tsv").unlink(missing_ok=True)
    blind_manifest = {
        "format": "wga-co-v2-blind-manifest",
        "frozen_plan_integrity_sha256": run_plan["frozen_plan_integrity_sha256"],
        "run_plan_integrity_sha256": run_plan["integrity_sha256"],
        "physical_tasks": len(final),
        "logical_tasks": len(logical_rows),
        "attempts": len(attempts),
        "failed_tasks": 0,
        "sha256": {
            name: digest(out / name)
            for name in ("frozen_plan.json", "run_plan.json", "choices.tsv", "tasks.tsv", "runs.tsv", "manifest.tsv", "attempts.tsv")
        },
    }
    blind_manifest["integrity_sha256"] = _canonical_digest(blind_manifest)
    _publish(out / "blind_manifest.json", blind_manifest)
    return blind_manifest


def _evaluate_decisions(design, summary_rows, per_tree_rows, blind_manifest, incomplete_stars):
    """Evaluate preregistered §4 acceptance rules (marked non-blind on dev_drill)."""
    thresholds = design["thresholds"]
    panel_type = design["panel_type"]
    primary_h = f"{thresholds['primary_height']:g}"
    by_hb = {(str(r["height"]), r["baseline"]): r for r in summary_rows}
    decisions = []

    def add(rule, observed, threshold_desc, passed, detail):
        status = "pass" if passed else "fail"
        if panel_type != "blind":
            status = f"dev_drill_{status}"
        decisions.append([rule, status, observed, threshold_desc, detail])

    # 1. Primary auto vs fixed at high height
    pri = by_hb.get((primary_h, "fixed"))
    if pri and pri.get("relative_reduction") is not None and pri.get("ci95_low") is not None:
        ok = (
            pri["relative_reduction"] >= thresholds["primary_mae_rel_reduction_min"]
            and pri["ci95_low"] > thresholds["primary_ci_low_gt"]
        )
        add(
            "primary_auto_vs_fixed_high",
            f"rel={pri['relative_reduction']:.4f}, ci95=[{pri['ci95_low']:.6g}, {pri['ci95_high']:.6g}]",
            f"rel>={thresholds['primary_mae_rel_reduction_min']}, ci95_low>{thresholds['primary_ci_low_gt']}",
            ok,
            f"wins={pri['wins']}/{pri['instances']}, worst={pri['worst_tree']} ({pri['worst_delta']:.6g})",
        )
    else:
        add("primary_auto_vs_fixed_high", "NA", "rel>=0.25, ci95_low>0", False, f"status={pri['status'] if pri else 'missing'}")

    # 2. Random3 control at high height
    rnd = by_hb.get((primary_h, "random3"))
    if rnd and rnd.get("ci95_low") is not None:
        ok = rnd["ci95_low"] > thresholds["random_control_ci_low_gt"]
        add(
            "random3_control_high",
            f"diff={rnd['base_minus_auto']:.6g}, ci95=[{rnd['ci95_low']:.6g}, {rnd['ci95_high']:.6g}]",
            f"ci95_low>{thresholds['random_control_ci_low_gt']}",
            ok,
            f"rel={rnd['relative_reduction']:.4f}, wins={rnd['wins']}/{rnd['instances']}",
        )
    else:
        add("random3_control_high", "NA", "ci95_low>0", False, f"status={rnd['status'] if rnd else 'missing'}")

    # 3. Low/mid MAE increase, all-height projected F1 drop, valid columns drop, topology
    for h in sorted(design["heights"]):
        h_str = f"{h:g}"
        row = by_hb.get((h_str, "fixed"))
        if not row or row.get("base_mae_W_T") is None or row.get("auto_mae_W_T") is None:
            add(f"guardrails_h{h_str}", "NA", "complete metrics", False, "incomplete")
            continue
        if h < thresholds["primary_height"]:
            inc = row["auto_mae_W_T"] - row["base_mae_W_T"]
            add(
                f"low_mid_mae_h{h_str}",
                f"{inc:+.6g}",
                f"<={thresholds['low_mid_mae_increase_max']}",
                inc <= thresholds["low_mid_mae_increase_max"],
                f"fixed={row['base_mae_W_T']:.6g}, auto={row['auto_mae_W_T']:.6g}",
            )
        f1_drop = row["base_mean_f1"] - row["auto_mean_f1"]
        add(
            f"projected_f1_h{h_str}",
            f"{f1_drop:+.6f}",
            f"<={thresholds['projected_f1_drop_max']}",
            f1_drop <= thresholds["projected_f1_drop_max"],
            f"fixed={row['base_mean_f1']:.6f}, auto={row['auto_mean_f1']:.6f}",
        )
        if "direct_f1_drop_max" in thresholds:
            h_trees = [t for t in sorted(per_tree_rows) if t.rsplit("_h", 1)[-1] == h_str]
            f_df1s = [
                per_tree_rows[t]["fixed"]["direct_f1"]
                for t in h_trees
                if "fixed" in per_tree_rows[t] and per_tree_rows[t]["fixed"].get("direct_f1") is not None
            ]
            a_df1s = [
                per_tree_rows[t]["auto15"]["direct_f1"]
                for t in h_trees
                if "auto15" in per_tree_rows[t] and per_tree_rows[t]["auto15"].get("direct_f1") is not None
            ]
            if len(f_df1s) == len(h_trees) and len(a_df1s) == len(h_trees) and h_trees:
                f_df1, a_df1 = mean(f_df1s), mean(a_df1s)
                df1_drop = f_df1 - a_df1
                add(
                    f"direct_f1_h{h_str}",
                    f"{df1_drop:+.6f}",
                    f"<={thresholds['direct_f1_drop_max']}",
                    df1_drop <= thresholds["direct_f1_drop_max"],
                    f"fixed={f_df1:.6f}, auto={a_df1:.6f}",
                )
        col_rel_drop = (
            (row["base_mean_sites"] - row["auto_mean_sites"]) / row["base_mean_sites"]
            if row["base_mean_sites"]
            else 0.0
        )
        add(
            f"valid_columns_h{h_str}",
            f"{col_rel_drop:+.6f}",
            f"<={thresholds['valid_columns_rel_drop_max']}",
            col_rel_drop <= thresholds["valid_columns_rel_drop_max"],
            f"fixed={row['base_mean_sites']:.1f}, auto={row['auto_mean_sites']:.1f}",
        )
        if row.get("base_rf_nonzero") is not None and row.get("auto_rf_nonzero") is not None:
            topo_ok = (
                row["auto_rf_nonzero"] <= row["base_rf_nonzero"]
                and row["auto_splits"] <= row["base_splits"]
            )
            add(
                f"topology_h{h_str}",
                f"rf_nz:{row['base_rf_nonzero']}->{row['auto_rf_nonzero']}, splits:{row['base_splits']}->{row['auto_splits']}",
                "auto <= fixed on both counts",
                topo_ok,
                f"instances={row['instances']}",
            )

    # 4. Completeness & integrity
    comp_ok = blind_manifest["failed_tasks"] == 0 and incomplete_stars == 0
    add(
        "completeness_and_integrity",
        f"failed={blind_manifest['failed_tasks']}, incomplete_stars={incomplete_stars}",
        "0 failed, 0 incomplete, 0 replayFail",
        comp_ok,
        f"physical={blind_manifest['physical_tasks']}, logical={blind_manifest['logical_tasks']}",
    )
    return decisions


def _unblind_and_score(out, config, run_plan, blind_manifest, payloads):
    """Only invoked AFTER blind_manifest.json locks all task outputs."""
    from bench_report import _aggregate_stars, _score_star, trees as report_trees
    from bench_tree import _split_differences

    design = config["design"]
    names = [f"sp{i:02d}" for i in range(design["taxa"])]
    fixed_ref = design["fixed_reference"]
    include_direct = bool(design.get("include_direct", True))
    include_transforms = bool(design.get("include_transforms", True))
    transform_modes = list(design.get("transform_modes", ["rot", "rc", "both"])) if include_transforms else []
    transform_strategies = list(design.get("transform_strategies", ["fixed", "auto15"])) if include_transforms else []
    include_single = bool(design.get("include_single_copy", True))
    include_mafft = bool(design.get("include_mafft", True))
    version = config["wga"]["sha256"]
    n_replicates = int(design["statistics"]["bootstrap_replicates"])
    rng_seed = int(design["statistics"]["bootstrap_seed"])

    per_tree_results = defaultdict(dict)
    oracle_info = {}
    instances = {
        f"s{s}_h{h:g}": (s, h)
        for s in sorted(design["seeds"])
        for h in sorted(design["heights"])
    }

    with TemporaryDirectory(dir=out) as tmp:
        stage = Path(tmp)
        for label, strategies in sorted(run_plan["selected"].items()):
            in_dir = out / "inputs" / label
            truth_dir = out / "truth" / label
            score_dir = out / "scored" / label
            score_dir.mkdir(parents=True, exist_ok=True)
            seqs = read(in_dir / "raw.fa")
            tree = Phylo.read(truth_dir / "truth.nwk", "newick")
            with np.load(truth_dir / "sites.npz") as archive:
                sites = {name: archive[name] for name in seqs}
            shifts = {
                row["leaf"]: int(row["shift"])
                for row in records(truth_dir / "shifts.tsv")
                if row["tree"] == label
            }

            scores = TreeScores(stage, score_dir, tree, seqs, sites, version)
            # Truth-center diagnostic (strictly post-unblinding!)
            avg_t = {
                name: float(np.mean([v[2] for pair, v in scores.t.items() if name in pair and v[2] is not None]))
                for name in names
            }
            oracle_order = sorted(names, key=lambda name: (avg_t[name], name))
            oracle_info[label] = {
                "oracle_ref": oracle_order[0],
                "ranks": {name: idx for idx, name in enumerate(oracle_order, 1)},
            }

            # Direct pairwise D
            if include_direct:
                direct = {}
                for a, b in itertools.combinations(names, 2):
                    proj_seq, coords = payloads[label, "raw", a, b]
                    direct[a, b] = distance(seqs[a], proj_seq)
                    mask = coords != 0
                    mapped_ids = np.zeros_like(sites[a])
                    mapped_ids[mask] = sites[b][np.abs(coords[mask]) - 1]
                    tp = int((mask & (mapped_ids == sites[a]) & (coords > 0)).sum())
                    pred = int(mask.sum())
                    truth_n = scores.t[a, b][0]
                    f1 = 2 * tp / (pred + truth_n) if pred + truth_n else None
                    table(
                        stage / "direct_pairs.tsv",
                        "tree mode ref a b tp pred truth f1",
                        [label, "raw", a, a, b, tp, pred, truth_n, f1],
                    )
                scores.save("D", direct, scores.t)

            # Raw stars for all unique selected references (fixed, auto15, random1..3)
            unique_refs = sorted(set(strategies.values()))
            truth_projs = {ref: scores.project(ref) for ref in unique_refs}
            if "fixed" in strategies:
                scores.save("P_fixed", truth_projs[strategies["fixed"]], scores.t)
            if "auto15" in strategies:
                scores.save("P_auto", truth_projs[strategies["auto15"]], scores.t)

            star_obs = {}
            for ref in unique_refs:
                msa = {ref: seqs[ref]}
                homologs = {ref: sites[ref]}
                forward = {ref: np.ones(len(seqs[ref]), dtype=bool)}
                for qry in names:
                    if qry == ref:
                        continue
                    proj_seq, coords = payloads[label, "raw", ref, qry]
                    msa[qry] = proj_seq
                    mask = coords != 0
                    mapped = np.zeros_like(sites[ref])
                    mapped[mask] = sites[qry][np.abs(coords[mask]) - 1]
                    homologs[qry] = mapped
                    forward[qry] = coords > 0
                ref_strategies = sorted(s for s, r in strategies.items() if r == ref)
                obs_dm = scores.star(
                    "raw", ref, msa, homologs, forward, truth_projs[ref], ref_strategies
                )
                star_obs[ref] = obs_dm
                if strategies.get("fixed") == ref:
                    scores.save("W_raw_fixed", obs_dm, scores.t)
                if strategies.get("auto15") == ref:
                    scores.save("W_raw_auto", obs_dm, scores.t)

            # Transform stars (reference row fixed untransformed; queries transformed)
            for mode in transform_modes:
                t_refs = sorted({strategies[s] for s in transform_strategies if s in strategies})
                for ref in t_refs:
                    msa = {ref: seqs[ref]}
                    homologs = {ref: sites[ref]}
                    forward = {ref: np.ones(len(seqs[ref]), dtype=bool)}
                    for qry in names:
                        if qry == ref:
                            continue
                        proj_seq, coords = payloads[label, mode, ref, qry]
                        msa[qry] = proj_seq
                        q_seq_t, q_sites_t = representation(seqs[qry], sites[qry], shifts[qry], mode)
                        expected_sign = expected_alignment_strand(mode, ref, qry, ref)
                        mask = coords != 0
                        mapped = np.zeros_like(sites[ref])
                        mapped[mask] = q_sites_t[np.abs(coords[mask]) - 1]
                        # Normalize orientation back to raw coordinates: if query was RC'd,
                        # a '-' alignment corresponds to '+' original orientation.
                        orig_forward = (coords > 0) if expected_sign == "+" else (coords < 0)
                        homologs[qry] = mapped
                        forward[qry] = orig_forward
                        tp = int((mask & (mapped == sites[ref]) & orig_forward).sum())
                        pred = int(mask.sum())
                        truth_n = scores.t[tuple(sorted((ref, qry)))][0]
                        f1 = 2 * tp / (pred + truth_n) if pred + truth_n else None
                        table(
                            stage / "direct_pairs.tsv",
                            "tree mode ref a b tp pred truth f1",
                            [label, mode, ref, ref, qry, tp, pred, truth_n, f1],
                        )
                    obs_t = matrices(msa)
                    t_strats = sorted(s for s in transform_strategies if strategies.get(s) == ref)
                    for a, b, tp, pred, truth_n, f1 in score_projected_pairs(
                        sites, homologs, forward, truth_matrix=scores.t
                    ):
                        for strat in t_strats:
                            table(
                                stage / "transform_pairs.tsv",
                                "tree mode strategy reference a b truth_sites pred tp f1 T P W version",
                                [
                                    label,
                                    mode,
                                    strat,
                                    ref,
                                    a,
                                    b,
                                    truth_n,
                                    pred,
                                    tp,
                                    f1,
                                    scores.t[a, b][2],
                                    truth_projs[ref][a, b][2],
                                    obs_t[a, b][2],
                                    version,
                                ],
                            )
                    scores.save(f"W_{mode}_{ref}", obs_t, scores.t)
                    if strategies.get("fixed") == ref:
                        scores.save(f"W_{mode}_fixed", obs_t, scores.t)
                    if strategies.get("auto15") == ref:
                        scores.save(f"W_{mode}_auto", obs_t, scores.t)
                    # Record transform vs raw invariance summary for each transform strategy
                    raw_obs = star_obs[ref]
                    jc_diffs = [
                        abs(obs_t[p][2] - raw_obs[p][2])
                        for p in raw_obs
                        if obs_t[p][2] is not None and raw_obs[p][2] is not None
                    ]
                    valid_t = len(jc_diffs)
                    for strat in t_strats:
                        table(
                            stage / "transforms_summary.tsv",
                            "tree mode strategy ref pairs valid_pairs mean_abs_jc_diff max_abs_jc_diff",
                            [
                                label,
                                mode,
                                strat,
                                ref,
                                len(raw_obs),
                                valid_t,
                                mean(jc_diffs) if valid_t == len(raw_obs) else None,
                                max(jc_diffs) if valid_t == len(raw_obs) else None,
                            ],
                        )

            # Single-copy W_single and MAFFT
            if include_single or include_mafft:
                single_truth = scores.single_copy_truth()
                t_single = matrices(single_truth)
                scores.save("T_single", t_single, t_single)

                def _project_single(msa_rows):
                    mask = np.frombuffer(msa_rows[fixed_ref].encode(), dtype="S1") != b"-"
                    return matrices(
                        {
                            name: np.frombuffer(seq.encode(), dtype="S1")[mask].tobytes().decode()
                            for name, seq in msa_rows.items()
                        }
                    )

                p_single = _project_single(single_truth)
                scores.save("P_single", p_single, t_single)

                if include_single:
                    unique_seqs = read(in_dir / "single.fa") if (in_dir / "single.fa").is_file() else {
                        name: read(in_dir / f"single.{name}.fa")[name] for name in names
                    }
                    w_single_rows = {fixed_ref: unique_seqs[fixed_ref]}
                    for qry in names:
                        if qry != fixed_ref:
                            w_single_rows[qry] = payloads[label, "single", fixed_ref, qry][0]
                    fasta(score_dir / "W_single.fa", w_single_rows)
                    scores.save("W_single", matrices(w_single_rows), t_single)

                if include_mafft:
                    mafft_rows = payloads[label, "mafft", "ALL", "ALL"]
                    scores.save("MAFFT_single", matrices(mafft_rows), t_single)
                    scores.save("MAFFT_projected", _project_single(mafft_rows), t_single)

        for path in stage.iterdir():
            path.replace(out / path.name)

    # Build per_tree.tsv and summary.tsv from pairs.tsv / trees.tsv / splits.tsv / lost.tsv
    trees_idx = {(r["tree"], r["method"]): r for r in records(out / "trees.tsv")}
    splits_idx = {(r["tree"], r["method"]): r for r in records(out / "splits.tsv")}
    lost_idx = {(r["tree"], r["ref"]): int(r["shared_lost"]) for r in records(out / "lost.tsv")}
    pair_groups = defaultdict(dict)
    for row in records(out / "pairs.tsv"):
        pair_groups[row["tree"], row["strategy"], row["reference"]][row["a"], row["b"]] = row

    for label, strategies in sorted(run_plan["selected"].items()):
        for strategy, ref in sorted(strategies.items()):
            pairs = pair_groups[label, strategy, ref]
            score = _score_star(label, strategy, ref, pairs)
            w_key = (label, f"W_raw_{ref}")
            p_key = (label, f"P_{ref}")
            t_key = (label, "T")
            rf_w = None if trees_idx[w_key]["rf"] == "NA" else float(trees_idx[w_key]["rf"])
            rf_p = None if trees_idx[p_key]["rf"] == "NA" else float(trees_idx[p_key]["rf"])
            rf_t = None if trees_idx[t_key]["rf"] == "NA" else float(trees_idx[t_key]["rf"])
            missing_s = splits_idx[w_key]["missing"]
            extra_s = splits_idx[w_key]["extra"]
            split_count = None if missing_s == "NA" else len(json.loads(missing_s))
            score.update(
                version=version,
                shared_lost=lost_idx[label, ref],
                rf_T=rf_t,
                rf_P=rf_p,
                rf=rf_w,
                splits=split_count,
                missing=missing_s,
                extra=extra_s,
                rf_nonzero=int(rf_w > 0) if rf_w is not None else None,
                oracle_ref=oracle_info[label]["oracle_ref"],
                oracle_rank=oracle_info[label]["ranks"][ref],
            )
            per_tree_results[label][strategy] = score

    # Compute paired summary contrasts (with design's rng_seed and bootstrap_replicates)
    seeds_map = {tree: s for tree, (s, _) in instances.items()}
    baselines = [s for s in design["strategies"] if s != "auto15"] or ["auto15"]
    summaries = []
    for baseline in baselines:
        strat_list = ("random1", "random2", "random3") if baseline == "random3" else (baseline,)
        controls = {
            tree: _aggregate_stars([per_tree_results[tree][s] for s in strat_list])
            for tree in instances
        }
        paired = "auto15" in design["strategies"] and baseline != "auto15"
        if paired:
            for tree, ctrl in controls.items():
                auto = per_tree_results[tree]["auto15"]
                if None not in (ctrl["mae_W_T"], auto["mae_W_T"]):
                    auto[baseline + "_minus_auto"] = ctrl["mae_W_T"] - auto["mae_W_T"]
        for height in [*sorted(design["heights"]), "all"]:
            subset = {t: v for t, v in controls.items() if height == "all" or instances[t][1] == height}
            auto_sub = {t: per_tree_results[t]["auto15"] for t in subset} if paired else {}
            h_label = "all" if height == "all" else f"{height:g}"
            row = _dev_summary(h_label, baseline, subset, auto_sub, seeds_map)
            # Re-run bootstrap if design overrides rng_seed/replicates (default matches 7554 / 20000).
            if (
                row.get("status") == "development"
                and (rng_seed != 7554 or n_replicates != 20000)
            ):
                from bench_validation import stratified_paired_bootstrap

                clusters = defaultdict(list)
                diffs = {}
                for t, ctrl in subset.items():
                    clusters[seeds_map[t]].append(t)
                    diffs[t] = ctrl["mae_W_T"] - auto_sub[t]["mae_W_T"]
                paired_seed = {s: mean(diffs[t] for t in ts) for s, ts in clusters.items()}
                zeros = dict.fromkeys(paired_seed, 0)
                ci = stratified_paired_bootstrap(
                    paired_seed, zeros, zeros, replicates=n_replicates, seed=rng_seed
                )
                row.update(
                    rng_seed=rng_seed,
                    bootstrap_draws=ci["replicates"],
                    ci95_low=ci["ci95_low"],
                    ci95_high=ci["ci95_high"],
                )
            if row.get("status") == "development":
                row["status"] = "blind" if design["panel_type"] == "blind" else "dev_drill"
            summaries.append(row)

    per_tree_fields = (
        "tree strategy reference pairs valid_f1 mean_f1 status bias_W_T mae_W_T bias_W_P mae_W_P mae_P_T "
        "version valid_pairs direct_valid_f1 direct_f1 mean_sites shared_lost "
        "rf_T rf_P rf splits missing extra oracle_ref oracle_rank fixed_minus_auto random3_minus_auto"
    )
    write(
        out / "per_tree.tsv",
        per_tree_fields,
        (
            [per_tree_results[t][s].get(k) for k in per_tree_fields.split()]
            for t in sorted(instances)
            for s in sorted(run_plan["selected"][t])
        ),
    )
    from bench_report import _DEV_METRICS

    summary_fields = (
        "height baseline candidate status instances valid_instances seed_clusters paired_seeds "
        "base_minus_auto relative_reduction relative_reduction_W_P ci95_low ci95_high rng_seed "
        "bootstrap_draws wins ties losses worst_tree worst_delta leave_one_seed_out "
        + " ".join(side + m for m in _DEV_METRICS for side in ("base_", "auto_"))
    )
    write(
        out / "summary.tsv",
        summary_fields,
        ([row.get(k) for k in summary_fields.split()] for row in summaries),
    )

    # Also emit standard tree effects/intervals/paired_effects tables.
    report_lines = []
    report_trees(out, report_lines)

    incomplete = sum(
        r["status"] != "ok" for scores_map in per_tree_results.values() for r in scores_map.values()
    )
    decisions = _evaluate_decisions(design, summaries, per_tree_results, blind_manifest, incomplete)
    write(out / "decision.tsv", "rule status observed threshold detail", decisions)

    md_lines = [
        f"# wga-co v2 冻结面板报告（{design['panel_type']}）",
        "",
        f"- 面板设计：`{design.get('name', 'v2')}`；种子数 {len(design['seeds'])}，树高 {design['heights']}，叶数 {design['taxa']}，quick={design['quick']}。",
        f"- 任务闭合：物理任务 {blind_manifest['physical_tasks']}（逻辑任务 {blind_manifest['logical_tasks']}），总尝试 {blind_manifest['attempts']}，失败 0，JC 不完整星形 {incomplete}。",
        "",
        "## 预登记判定表",
        "",
        "| 规则 | 状态 | 实测值 | 阈值 | 明细 |",
        "|---|---|---|---|---|",
    ]
    for row in decisions:
        md_lines.append(f"| `{row[0]}` | **{row[1]}** | {row[2]} | {row[3]} | {row[4]} |")
    md_lines += ["", "## 逐树与配对摘要", ""] + report_lines
    (out / "report.md").write_text("\n".join(md_lines) + "\n")

    verification = {
        "format": "wga-co-v2-verification",
        "panel_type": design["panel_type"],
        "frozen_plan_integrity_sha256": config["integrity_sha256"],
        "run_plan_integrity_sha256": run_plan["integrity_sha256"],
        "blind_manifest_integrity_sha256": blind_manifest["integrity_sha256"],
        "physical_tasks": blind_manifest["physical_tasks"],
        "logical_tasks": blind_manifest["logical_tasks"],
        "attempts": blind_manifest["attempts"],
        "incomplete_stars": incomplete,
        "sha256": {p.name: digest(p) for p in sorted(out.glob("*.tsv"))},
    }
    _publish(out / "verification.json", verification)
    return verification


def execute_v2(config_path, config, out, *, resume=False, skip_unblind=False):
    """Execute or resume a frozen v2 validation plan with blind truth isolation."""
    out = Path(out).resolve()
    config_path = Path(config_path).resolve()
    execution = config["execution"]

    # Enforce CPU affinity on this runner process so all child processes inherit it,
    # restoring the caller's original affinity on exit.
    affinity = execution.get("cpu_affinity") or []
    prev_affinity = (
        os.sched_getaffinity(0) if affinity and hasattr(os, "sched_setaffinity") else None
    )
    if prev_affinity is not None:
        os.sched_setaffinity(0, set(affinity))
    try:
        return _execute_v2_locked(
            config_path, config, out, resume=resume, skip_unblind=skip_unblind
        )
    finally:
        if prev_affinity is not None:
            os.sched_setaffinity(0, prev_affinity)


def _execute_v2_locked(config_path, config, out, *, resume=False, skip_unblind=False):
    execution = config["execution"]

    if not resume:
        if out.exists():
            raise FileExistsError(f"refusing to overwrite existing output directory: {out}")
        out.mkdir(parents=True, exist_ok=False)
        shutil.copy2(config_path, out / "frozen_plan.json")
        # Write a lockfile separate from mutable files.
        (out / ".lock").write_text(f"pid={os.getpid()}\n")
    else:
        if not (out / "frozen_plan.json").is_file() or not (out / "run_plan.json").is_file():
            raise FileNotFoundError(f"--resume requires existing frozen_plan.json and run_plan.json in {out}")
        if digest(out / "frozen_plan.json") != digest(config_path):
            raise ValueError("frozen_plan.json in output directory differs from supplied plan")
        if not (out / ".lock").exists():
            (out / ".lock").write_text(f"pid={os.getpid()}\n")

    with (out / ".lock").open("r+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run_plan = _check_run_plan(out, config) if resume else _prepare_blind_inputs(out, config)
        physical, logical = _build_task_graph(
            config, run_plan["selected"], run_plan["inputs_sha256"]
        )
        print(
            f"[v2] {len(logical)} logical / {len(physical)} physical tasks "
            f"({run_plan['physical_wga_tasks']} WGA + {run_plan['physical_mafft_tasks']} MAFFT)",
            flush=True,
        )
        (out / "verification.json").unlink(missing_ok=True)
        (out / "blind_manifest.json").unlink(missing_ok=True)

        env = _child_env(execution)
        mem_bytes = int(execution["memory_limit_gib_per_process"]) * 1024**3
        jobs = int(execution["jobs"])

        started = time.monotonic()
        progress_lock = Lock()
        stats = {
            "total_physical": len(physical),
            "completed": 0,
            "failed": 0,
            "max_rss_kib": 0,
            "total_cpu_s": 0.0,
        }

        def _update_progress(task, row):
            with progress_lock:
                stats["completed"] += 1
                if row["status"] not in SUCCESS:
                    stats["failed"] += 1
                if row.get("maxrss_kib") not in (None, "NA"):
                    stats["max_rss_kib"] = max(stats["max_rss_kib"], int(row["maxrss_kib"]))
                if row.get("cpu_s") not in (None, "NA"):
                    stats["total_cpu_s"] += float(row["cpu_s"])
                elapsed = time.monotonic() - started
                rate = stats["completed"] / elapsed if elapsed > 0 else 0.0
                remaining = len(physical) - stats["completed"]
                eta_s = remaining / rate if rate > 0 else None
                _publish(
                    out / "progress.json",
                    {
                        "phase": "blind_execution",
                        "completed": stats["completed"],
                        "total_physical": stats["total_physical"],
                        "remaining": remaining,
                        "failed": stats["failed"],
                        "elapsed_s": round(elapsed, 2),
                        "eta_s": round(eta_s, 2) if eta_s is not None else None,
                        "max_per_process_rss_kib": stats["max_rss_kib"],
                        "cumulative_cpu_s": round(stats["total_cpu_s"], 2),
                        "last_task": task.tag,
                        "last_status": row["status"],
                    },
                )

        history = {}
        payloads = {}
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            futures = {
                pool.submit(_run_physical_task, out, config, task, env, mem_bytes): task
                for task in physical
            }
            for future in as_completed(futures):
                task = futures[future]
                attempts, payload = future.result()
                history[task] = attempts
                if payload is not None:
                    payloads[task.tree, task.mode, task.ref, task.qry] = payload
                _update_progress(task, attempts[-1])

        blind_manifest = _write_blind_manifests(out, run_plan, logical, history)
        # Re-check run_plan integrity before unblinding.
        if _check_run_plan(out, config) != run_plan:
            raise ValueError("run_plan.json changed during blind execution")

        if skip_unblind:
            print(f"[v2] Blind execution locked (unblinding skipped): {out}", flush=True)
            return blind_manifest

        verification = _unblind_and_score(out, config, run_plan, blind_manifest, payloads)
        if verification["incomplete_stars"]:
            raise RuntimeError(
                f"{verification['incomplete_stars']} incomplete stars after unblinding; see per_tree.tsv"
            )
        print(f"[v2] Completed and verified: {out}", flush=True)
        return verification
