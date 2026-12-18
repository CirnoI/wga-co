"""Freeze, audit, and budget the independent whole-tree validation panel.

This module deliberately keeps the blind-run wrapper separate from
``bench_suite.py``: making a frozen plan is safe, and executing it requires an
explicit ``run-frozen`` command.  The design resamples complete simulated trees,
not the 190 correlated sequence pairs within a tree.
"""

import argparse
import csv
import hashlib
import itertools
import json
import math
import os
import platform
import re
import resource
import shutil
import statistics
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
FORMAT = "wga-co-tree-validation-v1"
TEST_SEEDS = list(range(31001, 31011))
DEV_SEEDS = list(range(21001, 21004))
HEIGHTS = [0.02, 0.05, 0.10]
TAXA = 20
BOOTSTRAPS = 2000
BENCH_FILES = (
    "bench_suite.py",
    "bench_tree.py",
    "bench_strict.py",
    "bench_organelle.py",
    "bench_stress.py",
    "bench_validation.py",
    "wga3.cpp",
)
RESOURCE_SCREEN = {
    "sizes_bp": [16000, 150000, 500000, 2000000],
    "repeat_backgrounds": ["ordinary", "high_repeat"],
    "thread_counts": [1, 2, 4, 8, 16, 24],
    "batch_counts": [5, 10, 20, 50],
    "warmups": 1,
    "timed_repeats": 5,
    "report": ["wall_s", "cpu_s", "maxrss_kib", "pairs_per_hour"],
    "rss_scope": "GNU time reports per-process max RSS, not aggregate tree RSS",
}


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def canonical_digest(config):
    body = {k: v for k, v in config.items() if k != "integrity_sha256"}
    data = json.dumps(body, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(data).hexdigest()


def make_frozen_config(path, wga=ROOT / "wga3", jobs=4, threads=1, timeout=600):
    """Write the locked test design and machine/tool fingerprints once."""
    path = Path(path)
    if path.exists():
        raise FileExistsError(f"refusing to overwrite frozen plan: {path}")
    if jobs < 1 or threads < 1 or timeout < 1:
        raise ValueError("jobs, threads, and timeout must be positive")
    wga = Path(wga).resolve()
    if not wga.is_file():
        raise FileNotFoundError(wga)
    absent = [name for name in BENCH_FILES if not (ROOT / name).is_file()]
    if absent:
        raise FileNotFoundError(f"missing benchmark sources: {', '.join(absent)}")
    affinity = sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else []
    if affinity and jobs > len(affinity):
        raise ValueError(f"jobs={jobs} exceeds available affinity CPUs={len(affinity)}")
    mem_available = _available_memory_bytes()
    reserve = 4 * 1024**3
    mem_per_job = max(1, min(6, int((mem_available - reserve) // (jobs * 1024**3))))
    if mem_available <= reserve or mem_per_job < 1:
        raise ValueError("insufficient available memory for a capped validation run")
    config = {
        "format": FORMAT,
        "created_utc": __import__("datetime").datetime.now(
            __import__("datetime").timezone.utc
        ).isoformat(),
        "design": {
            "panel": "tree",
            "seeds": TEST_SEEDS,
            "development_seeds_excluded": DEV_SEEDS,
            "heights": HEIGHTS,
            "taxa": TAXA,
            "quick": False,
            "no_repeats": False,
            "bootstrap_unit": "independent simulated tree",
            "bootstrap_replicates": BOOTSTRAPS,
            "bootstrap_seed": 554,
        },
        "execution": {
            "threads_per_alignment": threads,
            "jobs": jobs,
            "timeout_per_alignment_s": timeout,
            "memory_limit_gib_per_process": mem_per_job,
            "reserved_system_memory_gib": 4,
            "cpu_affinity": affinity[:jobs],
            "resource_scope": (
                "RLIMIT_AS applies to each process in the wrapper process tree; "
                "GNU time maxrss remains per process, not aggregate child-tree RSS"
            ),
        },
        "resource_screen_plan": RESOURCE_SCREEN,
        "machine": {
            "platform": platform.platform(),
            "python": sys.version,
            "affinity_cpus": affinity,
            "available_memory_bytes_at_freeze": mem_available,
        },
        "wga": {"path": str(wga), "sha256": sha256(wga)},
        "source_sha256": {name: sha256(ROOT / name) for name in BENCH_FILES},
    }
    config["integrity_sha256"] = canonical_digest(config)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x") as stream:
        json.dump(config, stream, indent=2, sort_keys=True)
        stream.write("\n")
    return config


def _available_memory_bytes():
    try:
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) * 1024
    except OSError:
        pass
    if hasattr(os, "sysconf"):
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_AVPHYS_PAGES")
    raise RuntimeError("cannot determine available memory")


def validate_frozen_config(path, check_environment=True):
    """Reject altered design, binary, source, or unavailable frozen resources."""
    path = Path(path).resolve()
    config = json.loads(path.read_text())
    if config.get("format") != FORMAT:
        raise ValueError("unsupported frozen-plan format")
    if config.get("integrity_sha256") != canonical_digest(config):
        raise ValueError("frozen-plan integrity hash mismatch")
    design = config["design"]
    if (
        design.get("seeds") != TEST_SEEDS
        or design.get("development_seeds_excluded") != DEV_SEEDS
        or design.get("heights") != HEIGHTS
        or design.get("taxa") != TAXA
        or design.get("quick") is not False
        or design.get("no_repeats") is not False
    ):
        raise ValueError("frozen blind-test design differs from the preregistered design")
    if set(design["seeds"]) & set(design["development_seeds_excluded"]):
        raise ValueError("development and test seeds overlap")
    for name, expected in config["source_sha256"].items():
        source = ROOT / name
        if not source.is_file() or sha256(source) != expected:
            raise ValueError(f"benchmark source changed since freeze: {source}")
    wga = Path(config["wga"]["path"])
    if not wga.is_file() or sha256(wga) != config["wga"]["sha256"]:
        raise ValueError(f"candidate binary changed or missing: {wga}")
    execution = config["execution"]
    if execution["jobs"] < 1 or execution["threads_per_alignment"] < 1:
        raise ValueError("invalid frozen resource settings")
    if execution["memory_limit_gib_per_process"] < 1:
        raise ValueError("invalid per-process memory limit")
    if check_environment:
        available = set(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else set()
        frozen = set(execution["cpu_affinity"])
        if frozen and not frozen.issubset(available):
            raise ValueError(f"frozen CPU affinity is unavailable: {sorted(frozen - available)}")
        needed = (
            execution["jobs"] * execution["memory_limit_gib_per_process"]
            + execution["reserved_system_memory_gib"]
        ) * 1024**3
        if _available_memory_bytes() < needed:
            raise ValueError("available memory is below the frozen resource budget")
    return config


def frozen_command(config):
    execution, design = config["execution"], config["design"]
    return [
        sys.executable,
        str(ROOT / "bench_suite.py"),
        "tree",
        "--wga",
        config["wga"]["path"],
        "--threads",
        str(execution["threads_per_alignment"]),
        "--jobs",
        str(execution["jobs"]),
        "--timeout",
        str(execution["timeout_per_alignment_s"]),
        "--taxa",
        str(design["taxa"]),
        "--seeds",
        *map(str, design["seeds"]),
        "--heights",
        *map(str, design["heights"]),
        "--out",
        "<OUTPUT_DIRECTORY>",
    ]


def run_frozen(config_path, out, dry_run=False):
    """Validate then optionally launch the frozen panel under resource limits."""
    config_path = Path(config_path).resolve()
    config = validate_frozen_config(config_path)
    out = Path(out).resolve()
    if out.exists():
        raise FileExistsError(f"refusing to use existing output directory: {out}")
    cmd = frozen_command(config)
    cmd[cmd.index("<OUTPUT_DIRECTORY>")] = str(out)
    if dry_run:
        return cmd

    execution = config["execution"]
    memory_limit = execution["memory_limit_gib_per_process"] * 1024**3
    affinity = execution["cpu_affinity"]

    def limit_resources():
        resource.setrlimit(resource.RLIMIT_AS, (memory_limit, memory_limit))
        if affinity and hasattr(os, "sched_setaffinity"):
            os.sched_setaffinity(0, set(affinity))

    result = subprocess.run(cmd, cwd=ROOT, preexec_fn=limit_resources, check=False)
    if out.is_dir():
        shutil.copy2(config_path, out / "frozen_plan.json")
    if result.returncode:
        raise subprocess.CalledProcessError(result.returncode, cmd)
    return cmd


def stratified_paired_bootstrap(a, b, strata, replicates=BOOTSTRAPS, seed=554):
    """Bootstrap tree-paired differences, preserving the per-height tree counts.

    ``a`` and ``b`` map tree IDs to one tree-level estimate (e.g. MAE).  Trees
    are the sampling units and must occur in both mappings and ``strata``.
    """
    shared = sorted(set(a) & set(b) & set(strata))
    if len(shared) < 2:
        raise ValueError("at least two paired independent trees are required")
    groups = defaultdict(list)
    diffs = {tree: float(a[tree]) - float(b[tree]) for tree in shared}
    for tree in shared:
        groups[str(strata[tree])].append(diffs[tree])
    if any(len(values) < 2 for values in groups.values()):
        raise ValueError("each stratum needs at least two independent trees")
    estimate = float(np.mean(list(diffs.values())))
    rng = np.random.default_rng(seed)
    samples = np.zeros(replicates, dtype=float)
    total = len(shared)
    for values in groups.values():
        values = np.asarray(values, dtype=float)
        draw = rng.integers(0, len(values), size=(replicates, len(values)))
        samples += values[draw].mean(axis=1) * (len(values) / total)
    lo, hi = np.quantile(samples, [0.025, 0.975])
    return {
        "paired_trees": len(shared),
        "strata": len(groups),
        "mean_difference": estimate,
        "ci95_low": float(lo),
        "ci95_high": float(hi),
        "replicates": replicates,
        "seed": seed,
    }


def paired_effect_rows(effects_path, replicates=BOOTSTRAPS, seed=554):
    """Build method-vs-method CIs using the same trees within each height."""
    effects = defaultdict(dict)
    strata = {}
    with Path(effects_path).open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            tree, method, baseline = row["tree"], row["method"], row["baseline"]
            height = tree.rsplit("_h", 1)[-1]
            strata[tree] = height
            for metric in ("bias", "mae"):
                if row[metric] != "NA":
                    effects[baseline, metric, method][tree] = float(row[metric])
    output = []
    groups = sorted({(baseline, metric) for baseline, metric, _ in effects})
    for baseline, metric in groups:
        methods = sorted(
            method for b, m, method in effects if b == baseline and m == metric
        )
        for method_a, method_b in itertools.combinations(methods, 2):
            a = effects[baseline, metric, method_a]
            b = effects[baseline, metric, method_b]
            shared = sorted(set(a) & set(b) & set(strata))
            counts = defaultdict(int)
            for tree in shared:
                counts[str(strata[tree])] += 1
            if len(shared) < 2 or any(n < 2 for n in counts.values()):
                # Do not pretend a single tree within a height can estimate
                # between-tree uncertainty. Keep the paired point estimate and
                # denominator visible, but leave its interval unavailable.
                result = {
                    "paired_trees": len(shared),
                    "strata": len(counts),
                    "mean_difference": (
                        float(np.mean([a[t] - b[t] for t in shared]))
                        if shared
                        else None
                    ),
                    "ci95_low": None,
                    "ci95_high": None,
                    "replicates": 0,
                    "seed": seed + len(output),
                    "status": "insufficient_trees_per_stratum",
                }
            else:
                result = stratified_paired_bootstrap(
                    a, b, strata, replicates, seed + len(output)
                )
                result["status"] = "ok"
            output.append(
                {
                    "baseline": baseline,
                    "metric": metric,
                    "method_a": method_a,
                    "method_b": method_b,
                    **result,
                }
            )
    return output


def write_paired_effects(effects_path, out_path, replicates=BOOTSTRAPS, seed=554):
    rows = paired_effect_rows(effects_path, replicates, seed)
    keys = [
        "baseline",
        "metric",
        "method_a",
        "method_b",
        "paired_trees",
        "strata",
        "mean_difference",
        "ci95_low",
        "ci95_high",
        "replicates",
        "seed",
        "status",
    ]
    with Path(out_path).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return rows


def read_runs(path):
    with Path(path).open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def tree_task_class(run_id):
    match = re.match(r"^s\d+_h\d+(?:\.\d+)?\.(.+)$", run_id)
    if not match:
        raise ValueError(f"unrecognized tree run ID: {run_id}")
    return match.group(1).split(".", 1)[0]


def tree_label(run_id):
    match = re.match(r"^(s\d+_h\d+(?:\.\d+)?)\.", run_id)
    if not match:
        raise ValueError(f"unrecognized tree run ID: {run_id}")
    return match.group(1)


def archive_tree_runs(folder):
    folder = Path(folder)
    config = json.loads((folder / "config.json").read_text())
    rows = read_runs(folder / "runs.tsv")
    by_tree = defaultdict(list)
    for row in rows:
        tree = tree_label(row["id"])
        by_tree[tree].append(row)
    quick = bool(config["args"].get("quick"))
    taxa = int(config["args"].get("taxa", TAXA))
    return config, by_tree, quick, taxa


def _tree_sequence_lengths(folder, labels):
    lengths = []
    for label in labels:
        paths = sorted((Path(folder) / label).glob("single.*.fa"))
        if not paths:
            continue
        rows = []
        for path in paths:
            sequence = "".join(
                line.strip() for line in path.read_text().splitlines() if not line.startswith(">")
            )
            if sequence:
                rows.append(len(sequence))
        if rows:
            lengths.append(statistics.mean(rows))
    return lengths


def estimate_full_tree_cost(quick_folder, pilot_folder, out_path=None, jobs=None):
    """Estimate 20-leaf full-length tree cost from quick-20 and full-4 pilots.

    The estimate scales the per-class median quick timing by the observed
    full/quick per-class timing ratio from a four-leaf development pilot, then
    applies the existing 20-leaf task mix.  It is explicitly an extrapolation,
    not a full 20-leaf measurement.
    """
    qconfig, qtrees, qquick, qtaxa = archive_tree_runs(quick_folder)
    pconfig, ptrees, pquick, ptaxa = archive_tree_runs(pilot_folder)
    if not qquick or qtaxa != TAXA:
        raise ValueError("quick archive must be the existing quick 20-leaf development run")
    if pquick or ptaxa != 4:
        raise ValueError("full-length pilot must be a non-quick four-leaf development run")
    qallrows = [r for tree in qtrees.values() for r in tree]
    pallrows = [r for tree in ptrees.values() for r in tree]
    qrows = [r for r in qallrows if r["status"] in ("ok", "no_hits")]
    prows = [r for r in pallrows if r["status"] in ("ok", "no_hits")]
    qclasses, pclasses = defaultdict(list), defaultdict(list)
    for row in qrows:
        qclasses[tree_task_class(row["id"])].append(float(row["wall_s"]))
    for row in prows:
        pclasses[tree_task_class(row["id"])].append(float(row["wall_s"]))
    if not qclasses or not pclasses:
        raise ValueError("no successful pair/task timings in development archives")

    qtask_counts = defaultdict(int)
    q_example = qtrees[sorted(qtrees)[0]]
    for row in q_example:
        if row["status"] in ("ok", "no_hits"):
            qtask_counts[tree_task_class(row["id"])] += 1
    quick_lengths = _tree_sequence_lengths(quick_folder, sorted(qtrees))
    pilot_lengths = _tree_sequence_lengths(pilot_folder, sorted(ptrees))
    if not quick_lengths or not pilot_lengths:
        raise ValueError("single-copy FASTA inputs are needed for the length-based MAFFT estimate")
    quick_length = statistics.median(quick_lengths)
    pilot_length = statistics.median(pilot_lengths)
    length_ratio = pilot_length / quick_length
    # MAFFT is a separate process class and belongs to the tree-level budget.
    model = {}
    for task_class, values in sorted(qtask_counts.items()):
        qmed = statistics.median(qclasses[task_class])
        if task_class == "mafft":
            # Preserve the 20-leaf quick sample count and scale only the input
            # length. The 4-leaf full pilot is not used as a 20-leaf timing.
            pmed = statistics.median(pclasses.get(task_class, [])) if pclasses.get(task_class) else None
            ratio = length_ratio
            estimate = qmed * ratio
            basis = (
                "quick-20 MAFFT median × median full4/quick20 single-copy input length; "
                "linear-in-length extrapolation, 4-leaf timing is context only"
            )
        elif pclasses.get(task_class):
            pmed = statistics.median(pclasses[task_class])
            ratio = pmed / qmed if qmed else 1.0
            estimate = qmed * ratio
            basis = "per-task mode median ratio, full-4 / quick-20"
        else:
            ratio = None
            estimate = qmed
            basis = "quick-20 median only; no matching full pilot task"
        model[task_class] = {
            "tasks_per_20_leaf_tree": qtask_counts[task_class],
            "quick20_median_wall_s": qmed,
            "full4_to_quick20_ratio": ratio,
            "full4_pilot_median_wall_s": pmed if task_class == "mafft" else None,
            "estimated_full20_median_wall_s": estimate,
            "estimated_serial_wall_s": estimate * qtask_counts[task_class],
            "basis": basis,
        }
    serial = sum(row["estimated_serial_wall_s"] for row in model.values())
    jobs = int(jobs or qconfig["args"].get("jobs", 1))
    if jobs < 1:
        raise ValueError("jobs must be positive")
    # Ceiling per task class is more conservative than summing all tasks then
    # dividing by jobs, while still not modeling stragglers or phase barriers.
    parallel = sum(
        math.ceil(row["tasks_per_20_leaf_tree"] / jobs)
        * row["estimated_full20_median_wall_s"]
        for row in model.values()
    )
    successful = len(qrows) + len(prows)
    pilot_args = pconfig["args"]
    expected_pilot_trees = [
        f"s{seed}_h{height:g}"
        for seed, height in itertools.product(pilot_args["seeds"], pilot_args["heights"])
    ]
    pilot_run_ids = {row["id"] for row in pallrows}
    missing_pilot_mafft = [
        f"{tree}.mafft" for tree in expected_pilot_trees if f"{tree}.mafft" not in pilot_run_ids
    ]
    pilot_rss = [int(r["maxrss_kib"]) for r in prows if r["maxrss_kib"] != "NA"]
    quick_rss = [int(r["maxrss_kib"]) for r in qrows if r["maxrss_kib"] != "NA"]
    pilot_by_height = defaultdict(list)
    for row in prows:
        pilot_by_height[tree_label(row["id"]).rsplit("_h", 1)[-1]].append(row)
    pilot_summary = {}
    for height, rows in sorted(pilot_by_height.items()):
        pairs = [r for r in rows if tree_task_class(r["id"]) != "mafft"]
        mafft = [r for r in rows if tree_task_class(r["id"]) == "mafft"]
        pair_times = [float(r["wall_s"]) for r in pairs]
        pilot_summary[height] = {
            "completed_tasks": len(rows),
            "successful_wga_pairs": len(pairs),
            "wga_pair_median_wall_s": statistics.median(pair_times) if pair_times else None,
            "wga_pair_p95_wall_s": float(np.quantile(pair_times, 0.95)) if pair_times else None,
            "wga_pair_max_wall_s": max(pair_times) if pair_times else None,
            "mafft_tasks_completed": len(mafft),
            "max_per_process_rss_kib": max(
                (int(r["maxrss_kib"]) for r in rows if r["maxrss_kib"] != "NA"),
                default=None,
            ),
        }
    result = {
        "quick_archive": str(Path(quick_folder).resolve()),
        "full_length_pilot_archive": str(Path(pilot_folder).resolve()),
        "quick_config_sha256": sha256(Path(quick_folder) / "config.json"),
        "pilot_config_sha256": sha256(Path(pilot_folder) / "config.json"),
        "quick_archive_is_quick": qquick,
        "pilot_is_quick": pquick,
        "quick_taxa": qtaxa,
        "pilot_taxa": ptaxa,
        "quick_median_single_copy_length_bp": quick_length,
        "pilot_median_single_copy_length_bp": pilot_length,
        "full_to_quick_length_ratio": length_ratio,
        "jobs_assumed": jobs,
        "tree_classes": model,
        "estimated_one_full_20_leaf_tree_serial_wall_s": serial,
        "estimated_one_full_20_leaf_tree_wall_s_at_jobs": parallel,
        "estimated_30_blind_trees_serial_core_hours": serial * 30 / 3600,
        "estimated_30_blind_trees_wall_hours_at_jobs": parallel * 30 / 3600,
        "timing_rows": {
            "successful": successful,
            "failed": sum(
                r["status"] not in ("ok", "no_hits") for r in [*qallrows, *pallrows]
            ),
            "quick_total": len(qallrows),
            "pilot_total": len(pallrows),
            "pilot_expected_tree_count": len(expected_pilot_trees),
            "pilot_missing_mafft": missing_pilot_mafft,
        },
        "observed_per_process_maxrss_kib": {
            "quick20_max": max(quick_rss) if quick_rss else None,
            "full4_pilot_max": max(pilot_rss) if pilot_rss else None,
        },
        "full4_pilot_observed_by_height": pilot_summary,
        "not_measured": [
            "full-length 20-leaf tree; each full-length pilot has only four leaves",
            "height 0.05 in the quick 20-leaf archive (mode ratios interpolate workload implicitly)",
            "full-length 20-leaf MAFFT; estimate holds 20 taxa fixed and assumes linear runtime in sequence length",
            "full-length four-leaf MAFFT at height 0.10 (pilot stopped before this final task)",
            "multi-tree load imbalance, concurrent memory, retries, and run-level overhead",
            "per-process RSS is not aggregate process-tree RSS",
        ],
        "estimator": (
            "mode-specific full-length-four-leaf / quick-twenty-leaf per-task median "
            "ratio multiplied by quick-twenty-leaf task counts; no measured full blind run"
        ),
    }
    if out_path:
        Path(out_path).parent.mkdir(parents=True, exist_ok=True)
        Path(out_path).write_text(json.dumps(result, indent=2) + "\n")
    return result


def markdown_estimate(result):
    lines = [
        "# v1.3 独立整树验证：开发集预算与冻结设计",
        "",
        "## 整树机时估算（非盲测实测）",
        "",
        "| 任务类 | 每棵20叶树次数 | quick 20叶中位秒 | 外推倍率（MAFFT按长度） | full 20叶估算秒/次 | 串行估算秒/树 |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for task, row in result["tree_classes"].items():
        ratio = row["full4_to_quick20_ratio"]
        lines.append(
            "| {} | {} | {:.3f} | {} | {:.3f} | {:.1f} |".format(
                task,
                row["tasks_per_20_leaf_tree"],
                row["quick20_median_wall_s"],
                "NA" if ratio is None else f"{ratio:.2f}×",
                row["estimated_full20_median_wall_s"],
                row["estimated_serial_wall_s"],
            )
        )
    pilot_detail = "; ".join(
        f"h={height}: n={row['successful_wga_pairs']} full-length 4-leaf WGA pairs, "
        f"median {row['wga_pair_median_wall_s']:.2f}s, "
        f"p95 {row['wga_pair_p95_wall_s']:.2f}s"
        for height, row in result["full4_pilot_observed_by_height"].items()
    )
    lines += [
        "",
        f"- 单棵20叶整树：串行约 **{result['estimated_one_full_20_leaf_tree_serial_wall_s'] / 3600:.2f} 核时**；按 `{result['jobs_assumed']}` 个并行任务估算墙钟约 **{result['estimated_one_full_20_leaf_tree_wall_s_at_jobs'] / 3600:.2f} 小时**。",
        f"- 盲测设计为30棵树；对应粗估 **{result['estimated_30_blind_trees_serial_core_hours']:.1f} 核时 / {result['estimated_30_blind_trees_wall_hours_at_jobs']:.1f} 墙钟小时**（树间可顺序安排；墙钟未计失败重试、启动、数据写入和负载不均）。",
        f"- 建议申请1.5倍缓冲机时：约 **{1.5 * result['estimated_30_blind_trees_wall_hours_at_jobs']:.1f} 墙钟小时**；这是排程裕量，不是置信区间。",
        "- 此估计仅用于机时规划，不运行盲测。quick 20叶归档为1/16长度；全长校准点是4叶开发树，不能当成正式20叶全长性能实测。",
        f"- 小pilot实测每进程最大RSS {result['observed_per_process_maxrss_kib']['full4_pilot_max']:,} KiB（4叶，不是20叶峰值）；共完成{result['timing_rows']['pilot_total']}项计时，未完成MAFFT：{', '.join(result['timing_rows']['pilot_missing_mafft']) or '无'}。",
        f"- 小pilot配对任务实测：{pilot_detail}。",
        "- MAFFT没有按full4/quick20时间比外推，而是保持20叶输入数，按观察到的单拷贝序列长度比例线性放大；该模型假设没有足够全长20叶MAFFT实测验证。",
        "",
        "## 边界、冻结与资源口径",
        "",
        "- 冻结设计：20叶；高度0.02/0.05/0.10；种子31001–31010；开发种子21001–21003明确排除；全长、低复杂度默认开启。",
        "- 运行预算固定为单进程线程数、jobs、逐比对超时、CPU affinity 和逐进程地址空间上限；GNU time 的 max RSS 仍按单进程解释，不宣称为进程树合计内存。冻结文件带可验证完整性摘要、源码及二进制 SHA-256；`run-frozen --dry-run` 不执行测试。",
        "- 资源评测预注册计划另列16/150/500/2000 kb、普通/高重复、线程1/2/4/8/16/24、批次5/10/20/50、1次预热+5次计时，并报告墙钟/CPU/RSS/对每小时；本轮没有运行这些长资源扫描。",
        "- 不确定性：高度0.05的20叶quick直接计时、全长20叶整树、内存并发峰值以及失败重试成本未测；小树pilot和快速归档不能替代这些实测。估算应视为偏粗的 planning range，而非95%统计区间。",
        "",
        "## 文件",
        "",
        "- `cost_estimate.json`：逐任务类明细和生成依据。",
        "- `frozen_plan.json`：盲测预注册配置（只冻结，不运行）。",
        "- `quick20_paired_effects.tsv`：既有quick开发档的同树配对bootstrap方法差。",
        "",
    ]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    freeze = sub.add_parser("freeze", help="write an immutable blind-test plan")
    freeze.add_argument("--out", type=Path, required=True)
    freeze.add_argument("--wga", type=Path, default=ROOT / "wga3")
    freeze.add_argument("--jobs", type=int, default=4)
    freeze.add_argument("--threads", type=int, default=1)
    freeze.add_argument("--timeout", type=int, default=600)
    check = sub.add_parser("check", help="verify frozen source and binary hashes")
    check.add_argument("plan", type=Path)
    run = sub.add_parser("run-frozen", help="explicitly launch a locked blind run")
    run.add_argument("plan", type=Path)
    run.add_argument("--out", type=Path, required=True)
    run.add_argument("--dry-run", action="store_true")
    pair = sub.add_parser("paired-bootstrap", help="write paired tree bootstrap CIs")
    pair.add_argument("effects", type=Path)
    pair.add_argument("--out", type=Path, required=True)
    pair.add_argument("--replicates", type=int, default=BOOTSTRAPS)
    pair.add_argument("--seed", type=int, default=554)
    est = sub.add_parser("estimate", help="estimate full 20-leaf tree costs")
    est.add_argument("--quick", type=Path, required=True)
    est.add_argument("--pilot", type=Path, required=True)
    est.add_argument("--out", type=Path, required=True)
    est.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    if args.command == "freeze":
        make_frozen_config(args.out, args.wga, args.jobs, args.threads, args.timeout)
        print(f"Frozen plan written: {args.out}")
    elif args.command == "check":
        config = validate_frozen_config(args.plan)
        print(f"OK {config['integrity_sha256']}")
    elif args.command == "run-frozen":
        print(json.dumps(run_frozen(args.plan, args.out, args.dry_run), indent=2))
    elif args.command == "paired-bootstrap":
        rows = write_paired_effects(args.effects, args.out, args.replicates, args.seed)
        print(f"Wrote {len(rows)} paired contrasts: {args.out}")
    elif args.command == "estimate":
        result = estimate_full_tree_cost(args.quick, args.pilot, args.out, args.jobs)
        Path(args.out).with_suffix(".md").write_text(markdown_estimate(result))
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
