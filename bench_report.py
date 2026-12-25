"""Rebuild a report using archived benchmark outputs, without rerunning alignment."""

import argparse
import csv
import itertools
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, median

import numpy as np
from bench_suite import Run, digest, read
from bench_tree import distance, infer, matrices, rf
from Bio import Phylo

ROOT = Path(__file__).resolve().parent


def records(path):
    if path.exists():
        with path.open() as f:
            yield from csv.DictReader(f, delimiter="\t")


def write(path, keys, rows):
    with path.open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(keys.split())
        for row in rows:
            w.writerow(["NA" if v is None else v for v in row])


def summarize(values):
    if not values:
        return [0, None, None, None]
    if len(values) < 2:
        return [1, values[0], None, None]
    boot = np.random.default_rng(554).choice(values, (2000, len(values))).mean(axis=1)
    return [len(values), mean(values), *np.quantile(boot, [0.025, 0.975])]


def _number(value):
    if value == "NA":
        return None
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"non-finite value: {value}")
    return result


def _equal(a, b):
    return a == b or (a is not None and b is not None and math.isclose(a, b, rel_tol=0, abs_tol=1e-12))


def validate_tree_distance_rows(rows, expected_names=None):
    """Load pair distances while rejecting duplicate, reversed, or missing pairs."""
    pair_sets = defaultdict(set)
    taxa = defaultdict(set)
    lookup = defaultdict(dict)
    seen = set()
    for row in rows:
        tree, method, a, b = row["tree"], row["method"], row["a"], row["b"]
        if a == b or a > b:
            raise ValueError(f"{tree}/{method}: invalid or reversed pair {a}/{b}")
        key = (tree, method, a, b)
        if key in seen:
            raise ValueError(f"{tree}/{method}: duplicate pair {a}/{b}")
        seen.add(key)
        pair_sets[tree, method].add((a, b))
        if method == "T":
            taxa[tree].update((a, b))
        jc = _number(row["jc"])
        if jc is not None and jc < 0:
            raise ValueError(f"{tree}/{method}/{a}/{b}: negative JC distance")
        lookup[tree, a, b][method] = jc

    expected_by_tree = {}
    for tree, names in taxa.items():
        declared = (
            expected_names.get(tree, names)
            if isinstance(expected_names, dict)
            else expected_names or names
        )
        declared = sorted(declared)
        if len(declared) != len(set(declared)):
            raise ValueError(f"{tree}: duplicate declared taxon IDs")
        expected = set(itertools.combinations(declared, 2))
        truth_pairs = pair_sets[tree, "T"]
        if truth_pairs != expected:
            raise ValueError(
                f"{tree}/T: incomplete truth pair matrix; "
                f"missing={sorted(expected - truth_pairs)[:5]}, "
                f"extra={sorted(truth_pairs - expected)[:5]}"
            )
        expected_by_tree[tree] = expected
        methods = {method for label, method in pair_sets if label == tree}
        for method in methods:
            observed = pair_sets[tree, method]
            if observed != expected:
                raise ValueError(
                    f"{tree}/{method}: incomplete pair matrix; "
                    f"missing={sorted(expected - observed)[:5]}, "
                    f"extra={sorted(observed - expected)[:5]}"
                )
    return lookup, expected_by_tree


def tree_method_comparisons(methods):
    """Return ordered (method, baseline) pairs for tree-level reporting."""
    comparisons = set()
    for method in methods:
        if method in ("P_fixed", "P_auto"):
            comparisons.add((method, "T"))
        if method == "W_raw_fixed":
            comparisons.add((method, "P_fixed"))
            comparisons.add((method, "T"))
        if method == "W_raw_auto":
            comparisons.add((method, "P_auto"))
            comparisons.add((method, "T"))
        if method.startswith("P_") and method not in ("P_single",):
            comparisons.add((method, "T"))
        if method.startswith("W_raw_"):
            projected_truth = "P_" + method.removeprefix("W_raw_")
            if projected_truth in methods:
                comparisons.add((method, projected_truth))
                comparisons.add((method, "T"))
    for method, baseline in [
        ("D", "T"),
        ("W_single", "P_single"),
        ("MAFFT_projected", "P_single"),
        ("MAFFT_single", "T_single"),
        ("P_single", "T_single"),
        ("T_single", "T"),
    ]:
        if method in methods and baseline in methods:
            comparisons.add((method, baseline))
    return sorted(comparisons)


_STAR_FIELDS = "tree strategy reference pairs valid_f1 mean_f1 status bias_W_T mae_W_T bias_W_P mae_W_P mae_P_T"


def _star_groups(tree, rows, names, expected):
    groups = defaultdict(dict)
    for row in rows:
        strategy, ref = row["strategy"], row["reference"]
        a, b = row["a"], row["b"]
        if a >= b:
            raise ValueError(f"{tree}/{strategy}/{ref}: invalid or reversed leaf pair {a}/{b}")
        group = groups[strategy, ref]
        if (a, b) in group:
            raise ValueError(f"{tree}/{strategy}/{ref}: duplicate leaf pair {a}/{b}")
        group[a, b] = row
    for (strategy, ref), pairs in groups.items():
        if ref not in names:
            raise ValueError(f"{tree}: unknown star reference {ref}")
        if pairs.keys() != expected:
            raise ValueError(
                f"{tree}/{strategy}/{ref}: incomplete star pair matrix; "
                f"missing={sorted(expected - pairs.keys())[:5]}, extra={sorted(pairs.keys() - expected)[:5]}"
            )
    return groups


def _score_star(tree, strategy, ref, pairs):
    """Direct rows are exactly the star-induced pairs incident on the reference."""
    f1s, direct, wt, wp, pt = [], [], [], [], []
    columns = 0
    for pair, row in pairs.items():
        truth, pred, tp = (int(row[key]) for key in ("truth_sites", "pred", "tp"))
        if not 0 <= tp <= min(pred, truth):
            raise ValueError(f"{tree}/{strategy}/{ref}/{pair}: invalid TP/pred/truth counts")
        columns += pred
        expected_f1 = 2 * tp / (pred + truth) if pred + truth else None
        if not _equal(_number(row["f1"]), expected_f1):
            raise ValueError(f"{tree}/{strategy}/{ref}/{pair}: stored F1 does not match TP/pred/truth")
        if expected_f1 is not None:
            f1s.append(expected_f1)
            if ref in pair:
                direct.append(expected_f1)
        t, p, w = (_number(row[key]) for key in ("T", "P", "W"))
        if None not in (t, p, w):
            wt.append(w - t)
            wp.append(w - p)
            pt.append(p - t)
    complete = len(wt) == len(pairs)
    return {
        "tree": tree, "strategy": strategy, "reference": ref,
        "pairs": len(pairs), "valid_pairs": len(wt), "valid_f1": len(f1s),
        "mean_f1": mean(f1s) if f1s else None, "direct_valid_f1": len(direct),
        "direct_f1": mean(direct) if direct else None, "mean_sites": columns / len(pairs),
        "status": "ok" if complete else "incomplete_jc",
        "bias_W_T": mean(wt) if complete else None, "mae_W_T": mean(map(abs, wt)) if complete else None,
        "bias_W_P": mean(wp) if complete else None, "mae_W_P": mean(map(abs, wp)) if complete else None,
        "mae_P_T": mean(map(abs, pt)) if complete else None,
    }


def recompute_star_pairs(folder):
    """Independently verify and rescore reference-star rows from star_pairs.tsv."""
    folder = Path(folder)
    source = folder / "star_pairs.tsv"
    raw_tables = {}
    if not source.is_file():
        return []
    for row in records(source):
        raw_tables.setdefault(row["tree"], []).append(row)
    selected_refs = {}
    for row in records(folder / "choices.tsv"):
        if row["strategy"] == "auto15" and row["selected"] == "1":
            if row["tree"] in selected_refs:
                raise ValueError(f"{row['tree']}: multiple automatic references selected")
            selected_refs[row["tree"]] = row["id"]

    output = []
    for tree, rows in sorted(raw_tables.items()):
        raw_fasta = folder / tree / "raw.fa"
        if not raw_fasta.is_file():
            raise ValueError(f"{tree}: missing raw.fa needed to validate star-pair denominator")
        expected_names = sorted(read(raw_fasta))
        expected = set(itertools.combinations(expected_names, 2))
        groups = _star_groups(tree, rows, expected_names, expected)
        for (strategy, reference), pairs in sorted(groups.items()):
            scores = _score_star(tree, strategy, reference, pairs)
            output.append([scores[key] for key in _STAR_FIELDS.split()])
        if tree not in selected_refs:
            raise ValueError(f"{tree}: automatic reference missing from choices.tsv")
        required = {("fixed", "sp00"), ("auto15", selected_refs[tree])}
        if not required.issubset(groups):
            raise ValueError(f"{tree}: selected automatic star is missing from star_pairs.tsv")

    write(folder / "star_recomputed.tsv", _STAR_FIELDS, output)
    return output


def validate_star_pair_distances(rows, distance_lookup):
    """Check each stored T/P/W value against its correctly keyed matrix row."""
    for row in rows:
        tree, reference = row["tree"], row["reference"]
        a, b = row["a"], row["b"]
        methods = distance_lookup.get((tree, a, b), {})
        for key, method in (("T", "T"), ("P", "P_" + reference), ("W", "W_raw_" + reference)):
            if method not in methods or not _equal(_number(row[key]), methods[method]):
                raise ValueError(
                    f"{tree}/{reference}/{a}/{b}: stored {key} value does not match "
                    f"the {key} matrix for this reference"
                )


def _require_keys(observed, expected, label):
    if observed != expected:
        raise ValueError(
            f"{label}: missing={sorted(expected - observed)[:5]}, extra={sorted(observed - expected)[:5]}"
        )


def _index(rows, fields, expected, label):
    keys = fields.split()
    result = {}
    for row in rows:
        key = tuple(row[k] for k in keys)
        if key in result:
            raise ValueError(f"{label}: duplicate {key}")
        result[key] = row
    _require_keys(result.keys(), expected, label)
    return result


def _dev_choices(folder, args, instances, names):
    from bench_star import random_references, strategy_references

    references = args["references"]
    random = random_references(args["seeds"], args["taxa"]) if "random3" in references else {}
    choices = defaultdict(list)
    for row in records(folder / "choices.tsv"):
        choices[row["tree"]].append(row)
    _require_keys(choices.keys(), instances.keys(), "choices.tsv instances")
    selected, lengths = {}, {}
    for tree, (seed, _) in instances.items():
        path = folder / tree / "raw.fa"
        sizes = {name: len(seq) for name, seq in read(path).items()}
        _require_keys(sizes.keys(), names, f"{tree}/raw.fa")
        lengths[tree] = sizes
        checksum = digest(path)
        rows = choices[tree]
        auto = None
        if "auto" in references:
            candidates = [row for row in rows if row["strategy"] == "auto15"]
            _require_keys({r["id"] for r in candidates}, names, f"{tree}/auto15 candidates")
            # Infinite scores exclude individual leaves, not a finite medoid.
            ranked = [(float(r["score"]), r["id"]) for r in candidates]
            if any(math.isnan(score) or score < 0 for score, _ in ranked):
                raise ValueError(f"{tree}: invalid reference score")
            best, auto = min(ranked)
            if not math.isfinite(best):
                raise ValueError(f"{tree}: no finite automatic reference")
        refs = strategy_references(references, auto, random.get(seed, ()))
        expected = {(s, name) for s, ref in refs.items() for name in (names if s == "auto15" else [ref])}
        for (strategy, name), row in _index(rows, "strategy id", expected, f"{tree}/choices.tsv").items():
            ref = refs[strategy]
            if (ref not in names or row["ref"] != ref or row["selected"] != str(int(name == ref))
                    or row["input_sha256"] != checksum):
                raise ValueError(f"{tree}/{strategy}/{name}: reference selection or FASTA mismatch")
        selected[tree] = refs
    return selected, lengths


def _dev_matrices(folder, names, physical, lengths):
    methods = {(tree, "T") for tree in lengths}
    methods.update((tree, prefix + ref) for tree, ref in physical for prefix in ("P_", "W_raw_"))
    rows = list(records(folder / "distances.tsv"))
    _require_keys({(r["tree"], r["method"]) for r in rows}, methods, "distances.tsv methods")
    lookup, expected = validate_tree_distance_rows(rows, names)
    sites = defaultdict(dict)
    deltas = defaultdict(list)
    for row in rows:
        tree, method, a, b = (row[k] for k in ("tree", "method", "a", "b"))
        values = lookup[tree, a, b]
        t, d = values["T"], values[method]
        if not _equal(t, _number(row["truth_jc"])):
            raise ValueError(f"{tree}/{method}/{a}/{b}: mismatched T matrix")
        n, p = int(row["sites"]), _number(row["p"])
        if (not 0 <= n <= min(lengths[tree][a], lengths[tree][b]) or
                (p is not None and not 0 <= p <= 1) or (not n and (p is not None or d is not None))):
            raise ValueError(f"{tree}/{method}/{a}/{b}: invalid sites or mismatch fraction")
        sites[tree, a, b][method] = n
        if d is not None and t is not None:
            deltas[tree, method].append(d - t)
    trees = _index(records(folder / "trees.tsv"), "tree method", methods, "trees.tsv")
    splits = _index(records(folder / "splits.tsv"), "tree method", methods, "splits.tsv")
    topology = {}
    for key, row in trees.items():
        tree, method = key
        diffs = deltas[key]
        bias, mae = _number(row["bias"]), _number(row["mae"])
        if (int(row["valid_pairs"]) != len(diffs) or
                (diffs and (not _equal(bias, mean(diffs)) or not _equal(mae, mean(map(abs, diffs)))))):
            raise ValueError(f"{key}: trees.tsv disagrees with paired distances")
        value = _number(row["rf"])
        missing, extra = splits[key]["missing"], splits[key]["extra"]
        count = None
        if any(lookup[tree, a, b][method] is None for a, b in expected[tree]):
            if value is not None or missing != "NA" or extra != "NA":
                raise ValueError(f"{key}: NJ undefined for incomplete JC matrix")
        else:
            def split_set(text):
                items = json.loads(text)
                result = set()
                for side in items:
                    leaves = set(side)
                    if (not isinstance(side, list) or not leaves <= names or len(leaves) != len(side)
                            or not 2 <= len(leaves) <= len(names) - 2):
                        raise ValueError(f"{key}: invalid split {side}")
                    result.add(min(tuple(sorted(leaves)), tuple(sorted(names - leaves))))
                if not isinstance(items, list) or len(result) != len(items):
                    raise ValueError(f"{key}: invalid or duplicate splits")
                return result

            lost, gained = split_set(missing), split_set(extra)
            count = len(lost)
            if (lost & gained or count != len(gained) or count > len(names) - 3
                    or not _equal(value, count / (len(names) - 3))):
                raise ValueError(f"{key}: inconsistent RF and split differences")
        topology[key] = dict(rf=value, splits=count, missing=missing, extra=extra)
    return lookup, expected, sites, topology


_DEV_METRICS = ("mae_W_T", "bias_W_T", "mae_W_P", "bias_W_P", "mae_P_T", "mean_f1",
                "mean_sites", "rf_nonzero", "splits")


def _aggregate_stars(rows, totals=False):
    # A random reference contributes 1/3 of a tree, including in topology counts.
    result = {}
    for metric in _DEV_METRICS:
        values = [r[metric] for r in rows]
        aggregate = sum if totals and metric in ("rf_nonzero", "splits") else mean
        result[metric] = None if None in values else aggregate(values)
    return result


def _dev_summary(height, baseline, controls, auto, seeds):
    """One control and one auto E per instance, then one paired draw per seed."""
    from bench_validation import stratified_paired_bootstrap

    base = _aggregate_stars(controls.values(), totals=True)
    candidate = _aggregate_stars(auto.values(), totals=True) if auto else {}
    diffs = {}
    clusters = defaultdict(list)
    for tree, row in controls.items():
        clusters[seeds[tree]].append(tree)
        if auto and row["mae_W_T"] is not None and auto[tree]["mae_W_T"] is not None:
            diffs[tree] = row["mae_W_T"] - auto[tree]["mae_W_T"]
    complete = [seed for seed, trees in clusters.items() if all(t in diffs for t in trees)]
    valid = len(diffs) if auto else sum(r["mae_W_T"] is not None for r in controls.values())
    result = dict(height=height, baseline=baseline, candidate="auto15" if auto else None,
                  instances=len(controls), valid_instances=valid, seed_clusters=len(clusters),
                  paired_seeds=len(complete), rng_seed=7554, bootstrap_draws=0)
    for metric in _DEV_METRICS:
        result["base_" + metric] = base[metric]
        result["auto_" + metric] = candidate.get(metric)
    if base["mae_W_T"] is None or (auto and candidate["mae_W_T"] is None):
        return dict(result, status="incomplete_jc")
    if not auto:
        return dict(result, status="unpaired")
    worst = min(diffs, key=diffs.get)
    result.update(base_minus_auto=mean(diffs.values()), worst_tree=worst, worst_delta=diffs[worst],
                  wins=sum(d > 0 for d in diffs.values()), ties=sum(d == 0 for d in diffs.values()),
                  losses=sum(d < 0 for d in diffs.values()))
    for metric, field in (("mae_W_T", "relative_reduction"), ("mae_W_P", "relative_reduction_W_P")):
        if base[metric]:
            result[field] = 1 - candidate[metric] / base[metric]
    if len(complete) < 2:
        return dict(result, status="insufficient_complete_seed_clusters")
    paired = {seed: mean(diffs[t] for t in trees) for seed, trees in clusters.items()}
    zeros = dict.fromkeys(paired, 0)
    ci = stratified_paired_bootstrap(paired, zeros, zeros, replicates=20000, seed=result["rng_seed"])
    loo = {seed: mean(d for s, d in paired.items() if s != seed) for seed in sorted(paired)}
    return dict(result, status="development", bootstrap_draws=ci["replicates"],
                ci95_low=ci["ci95_low"], ci95_high=ci["ci95_high"], leave_one_seed_out=json.dumps(loo))


def _dev_stars(folder, args, runs, planned, errors, lines):
    instances = {f"s{s}_h{h}": (s, h) for s in args["seeds"] for h in args["heights"]}
    names = {f"sp{i:02d}" for i in range(args["taxa"])}
    if (not instances or len(names) < 4 or not args["references"] or
            any(len(set(args[k])) != len(args[k]) for k in ("seeds", "heights", "references"))):
        raise ValueError("invalid or duplicate star panel entries")
    selected, lengths = _dev_choices(folder, args, instances, names)
    physical = {(tree, ref) for tree, refs in selected.items() for ref in refs.values()}
    tasks = {(f"{tree}.raw.{ref}.{q}",) for tree, ref in physical for q in names if q != ref}
    _index(planned, "id", tasks, "manifest.tsv")
    _index(runs, "id", tasks, "runs.tsv")
    if errors or any(r["status"] not in ("ok", "no_hits") or r["replayFail"] != "0" for r in runs):
        raise ValueError("failed star task or replay")
    lookup, expected, sites, topology = _dev_matrices(folder, names, physical, lengths)
    lost = _index(records(folder / "lost.tsv"), "tree ref", physical, "lost.tsv")
    tables = defaultdict(list)
    versions = set()
    for row in records(folder / "pairs.tsv"):
        tables[row["tree"]].append(row)
        versions.add(row["version"])
    _require_keys(tables.keys(), instances.keys(), "pairs.tsv instances")
    if len(versions) != 1 or versions & {"NA", "", None}:
        raise ValueError("missing or inconsistent pairs.tsv version")
    version = versions.pop()
    results = defaultdict(dict)
    for tree, rows in tables.items():
        groups = _star_groups(tree, rows, names, expected[tree])
        _require_keys(groups.keys(), set(selected[tree].items()), f"{tree}/pairs.tsv strategies")
        validate_star_pair_distances(rows, lookup)
        aliases = {}
        for (strategy, ref), pairs in groups.items():
            p, w = "P_" + ref, "W_raw_" + ref
            first = aliases.setdefault(ref, pairs)
            for (a, b), row in pairs.items():
                n = sites[tree, a, b]
                if (int(row["truth_sites"]) != n["T"] or int(row["pred"]) != n[w]
                        or int(row["tp"]) != int(first[a, b]["tp"]) or n[p] > n["T"]
                        or max(n[p], n[w]) > lengths[tree][ref]):
                    raise ValueError(f"{tree}/{strategy}/{ref}/{a}/{b}: inconsistent site counts")
                if ref in (a, b) and (n[p] != n["T"] or not _equal(lookup[tree, a, b][p], lookup[tree, a, b]["T"])):
                    raise ValueError(f"{tree}/{ref}/{a}/{b}: projection changed a direct truth pair")
            score = _score_star(tree, strategy, ref, pairs)
            shared_lost = int(lost[tree, ref]["shared_lost"])
            if shared_lost < 0:
                raise ValueError(f"{tree}/{ref}: negative shared_lost")
            score.update(version=version, shared_lost=shared_lost, **topology[tree, w],
                         rf_T=topology[tree, "T"]["rf"], rf_P=topology[tree, p]["rf"])
            score["rf_nonzero"] = int(score["rf"] > 0) if score["rf"] is not None else None
            results[tree][strategy] = score

    summaries = []
    seeds = {tree: s for tree, (s, _) in instances.items()}
    baselines = [ref for ref in args["references"] if ref != "auto"] or ["auto"]
    for requested in baselines:
        baseline = {"sp00": "fixed", "auto": "auto15"}.get(requested, requested)
        strategies = ("random1", "random2", "random3") if baseline == "random3" else (baseline,)
        controls = {tree: _aggregate_stars([results[tree][s] for s in strategies]) for tree in instances}
        paired = "auto" in args["references"] and requested != "auto"
        if paired:
            for tree, control in controls.items():
                auto = results[tree]["auto15"]
                if None not in (control["mae_W_T"], auto["mae_W_T"]):
                    auto[baseline + "_minus_auto"] = control["mae_W_T"] - auto["mae_W_T"]
        for height in [*args["heights"], "all"]:
            subset = {t: v for t, v in controls.items() if height == "all" or instances[t][1] == height}
            auto = {t: results[t]["auto15"] for t in subset} if paired else {}
            summaries.append(_dev_summary(height, baseline, subset, auto, seeds))
    fields = (_STAR_FIELDS + " version valid_pairs direct_valid_f1 direct_f1 mean_sites shared_lost "
              "rf_T rf_P rf splits missing extra fixed_minus_auto random3_minus_auto")
    write(folder / "per_tree.tsv", fields,
          ([results[t][s].get(k) for k in fields.split()] for t in instances for s in selected[t]))
    fields = ("height baseline candidate status instances valid_instances seed_clusters paired_seeds "
              "base_minus_auto relative_reduction relative_reduction_W_P ci95_low ci95_high rng_seed "
              "bootstrap_draws wins ties losses worst_tree worst_delta leave_one_seed_out "
              + " ".join(side + m for m in _DEV_METRICS for side in ("base_", "auto_")))
    write(folder / "summary.tsv", fields, ([row.get(k) for k in fields.split()] for row in summaries))
    incomplete = sum(r["status"] != "ok" for scores in results.values() for r in scores.values())
    lines.append(
        f"星形开发集：{len(instances)} 个实例，{sum(map(len, results.values()))} 个逻辑策略结果，"
        f"{len(physical)} 个实际参考，{incomplete} 个结果 JC 不完整。"
        "[逐树结果](per_tree.tsv) 的直接 F1 仅含参考参与的叶对，投影 F1 含全部叶对。"
    )
    lines.append(
        "[配对结果](summary.tsv) 为对照减自动的树级 MAE 差，正值表示改善。random3 先在树内平均三个随机参考，"
        "跨档按种子聚类，胜平负和最差实例按树计算。仅用于开发，不作盲测通过判定。"
    )


def verify_legacy_star_results(folder, out_path=None, taxa_count=20):
    """Independently verify the archived v1.4 fixed/auto pair results.

    This checker consumes the archived per-pair output, not the original scorer
    or a rerun alignment. It validates all 190 unique leaf pairs per logical
    strategy, re-derives F1/MAE/bias/topology, and compares every per-tree and
    summary value (including the historical bootstrap draws) with the archive.
    """
    folder = Path(folder).resolve()
    pair_rows = list(records(folder / "pairs.tsv"))
    per_tree_rows = list(records(folder / "per_tree.tsv"))
    summary_rows = list(records(folder / "summary.tsv"))
    if not pair_rows or not per_tree_rows or not summary_rows:
        raise ValueError("legacy results require pairs.tsv, per_tree.tsv, and summary.tsv")
    expected_names = [f"sp{i:02d}" for i in range(taxa_count)]
    expected_pairs = set(itertools.combinations(expected_names, 2))
    per_tree = {row["tree"]: row for row in per_tree_rows}
    if len(per_tree) != len(per_tree_rows):
        raise ValueError("duplicate tree row in archived per_tree.tsv")
    verification_path = (
        ROOT
        / "bench_runs/v13_validation/blind16_resume_20261216/combined/verification.json"
    )
    verification = json.loads(verification_path.read_text())
    truth_dirs = {
        row["tree"]: Path(row["directory"]) / row["tree"]
        for row in verification["methods_by_tree"]
    }

    grouped = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    seen_keys = set()
    for row in pair_rows:
        tree, reference = row["tree"], row["ref"]
        a, b = row["a"], row["b"]
        if a >= b:
            raise ValueError(f"{tree}/{reference}: invalid or reversed pair {a}/{b}")
        if a not in expected_names or b not in expected_names:
            raise ValueError(f"{tree}/{reference}: unknown taxon pair {a}/{b}")
        key = (tree, reference, a, b)
        seen_keys.add(key)
        grouped[tree][reference][(a, b)].append(row)
    if set(grouped) != set(per_tree):
        raise ValueError("pair-table and per-tree instance sets differ")

    recomputed = []
    tree_metrics = {}
    for tree_id, summary in sorted(per_tree.items()):
        auto_ref = summary["ref"]
        if tree_id not in truth_dirs or not (truth_dirs[tree_id] / "truth.nwk").is_file():
            raise ValueError(f"{tree_id}: missing archived truth tree for RF replay")
        references = grouped[tree_id]
        required_refs = {"sp00", auto_ref}
        if not required_refs.issubset(references):
            raise ValueError(f"{tree_id}: missing fixed sp00 or selected auto reference rows")
        metrics_for_tree = {}
        for strategy, reference in [("fixed", "sp00"), ("auto", auto_ref)]:
            by_pair = references[reference]
            if set(by_pair) != expected_pairs:
                missing = sorted(expected_pairs - set(by_pair))
                extra = sorted(set(by_pair) - expected_pairs)
                raise ValueError(
                    f"{tree_id}/{strategy}/{reference}: incomplete pair matrix; "
                    f"missing={missing[:5]}, extra={extra[:5]}"
                )
            occurrence = 2 if auto_ref == "sp00" else 1
            if any(len(values) != occurrence for values in by_pair.values()):
                raise ValueError(
                    f"{tree_id}/{strategy}/{reference}: duplicate/missing logical pair result"
                )
            selected_index = 0 if strategy == "fixed" or auto_ref != "sp00" else 1
            selected_rows = [values[selected_index] for _, values in sorted(by_pair.items())]
            f1s, pred_sites, wt, wp, pt = [], [], [], [], []
            w_matrix = {}
            for row in selected_rows:
                pair = (row["a"], row["b"])
                true_n, pred, tp = int(row["truth_sites"]), int(row["sites"]), int(row["tp"])
                if tp > pred or tp > true_n:
                    raise ValueError(f"{tree_id}/{strategy}/{pair}: TP exceeds denominator")
                expected_f1 = 2 * tp / (pred + true_n) if pred + true_n else None
                actual_f1 = None if row["f1"] == "NA" else float(row["f1"])
                if expected_f1 is None:
                    if actual_f1 is not None:
                        raise ValueError(f"{tree_id}/{strategy}/{pair}: unexpected F1 with zero denominator")
                elif actual_f1 is None or not np.isclose(actual_f1, expected_f1, atol=1e-12, rtol=0):
                    raise ValueError(f"{tree_id}/{strategy}/{pair}: F1 mismatch")
                if actual_f1 is not None:
                    f1s.append(actual_f1)
                tjc, pjc, wjc = (float(row[k]) for k in ("T", "P", "W"))
                wt.append(wjc - tjc)
                wp.append(wjc - pjc)
                pt.append(pjc - tjc)
                pred_sites.append(pred)
                w_matrix[pair] = (pred, None, wjc)
            truth_tree = Phylo.read(truth_dirs[tree_id] / "truth.nwk", "newick")
            inferred = infer(expected_names, w_matrix)
            if inferred is None:
                raise ValueError(f"{tree_id}/{strategy}: could not infer tree from archived W distances")
            rf_value = rf(truth_tree, inferred)
            metrics = {
                "wt": float(np.mean(np.abs(wt))),
                "wp": float(np.mean(np.abs(wp))),
                "pt": float(np.mean(np.abs(pt))),
                "bias": float(np.mean(wt)),
                "f1": float(np.mean(f1s)),
                "sites": float(np.mean(pred_sites)),
                "rf": float(rf_value),
                "splits": int(round(17 * rf_value)),
            }
            metrics_for_tree[strategy] = metrics
            fields = {"wt": "wt", "wp": "wp", "pt": "pt", "bias": "bias", "f1": "f1", "sites": "sites", "rf": "rf", "splits": "splits"}
            for metric, key in fields.items():
                actual = float(summary[f"{strategy}_{key}"])
                expected_value = metrics[metric]
                if not np.isclose(actual, expected_value, atol=1e-10, rtol=0):
                    raise ValueError(
                        f"{tree_id}/{strategy}/{metric}: archived per-tree value {actual} "
                        f"differs from independent recomputation {expected_value}"
                    )
            recomputed.append(
                [
                    tree_id,
                    summary["h"],
                    strategy,
                    reference,
                    len(selected_rows),
                    metrics["wt"],
                    metrics["wp"],
                    metrics["pt"],
                    metrics["bias"],
                    metrics["f1"],
                    metrics["sites"],
                    metrics["rf"],
                    metrics["splits"],
                    "ok",
                ]
            )
        tree_metrics[tree_id] = metrics_for_tree

    expected_record_keys = {
        (tree, reference, a, b)
        for tree, references in grouped.items()
        for reference, pairs in references.items()
        for a, b in pairs
    }
    if len(seen_keys) != len(expected_record_keys):
        raise ValueError("duplicate archived pair rows detected")

    metric_keys = ["wt", "wp", "pt", "bias", "f1", "sites", "rf", "splits"]
    summaries = []
    for stored in summary_rows:
        metric = stored["metric"]
        if metric not in metric_keys:
            raise ValueError(f"unknown summary metric: {metric}")
        if stored["height"] == "all":
            seed_values = defaultdict(lambda: {"fixed": [], "auto": []})
            for tree_id, per_strategy in tree_metrics.items():
                seed_id = tree_id.split("_", 1)[0]
                for strategy in ("fixed", "auto"):
                    seed_values[seed_id][strategy].append(per_strategy[strategy][metric])
            values = {
                strategy: [float(np.mean(row[strategy])) for seed_id, row in sorted(seed_values.items())]
                for strategy in ("fixed", "auto")
            }
            cluster_count = len(seed_values)
            instance_count = len(tree_metrics)
            wins = sum(
                data["fixed"][metric] > data["auto"][metric]
                for data in tree_metrics.values()
            )
        else:
            selected = [
                (tree_id, data)
                for tree_id, data in tree_metrics.items()
                if per_tree[tree_id]["h"] == stored["height"]
            ]
            values = {
                strategy: [data[strategy][metric] for _, data in sorted(selected)]
                for strategy in ("fixed", "auto")
            }
            cluster_count = len(values["fixed"])
            instance_count = cluster_count
            wins = int(np.sum(np.asarray(values["fixed"]) > np.asarray(values["auto"])))
        differences = np.asarray(values["fixed"], dtype=float) - np.asarray(values["auto"], dtype=float)
        draws_count = int(stored["bootstrap_draws"])
        rng_seed = int(stored["rng_seed"])
        draws = np.random.default_rng(rng_seed).choice(
            differences, (draws_count, len(differences))
        ).mean(axis=1)
        low, high = np.quantile(draws, [0.025, 0.975])
        derived = {
            "fixed": float(np.mean(values["fixed"])),
            "auto": float(np.mean(values["auto"])),
            "fixed_minus_auto": float(np.mean(differences)),
            "ci025": float(low),
            "ci975": float(high),
            "n_fixed_gt_auto": int(wins),
            "instances": instance_count,
            "seed_clusters": cluster_count if stored["height"] == "all" else cluster_count,
        }
        for key, value in derived.items():
            actual = float(stored[key]) if key not in ("instances", "seed_clusters", "n_fixed_gt_auto") else int(stored[key])
            if isinstance(value, float):
                matches = np.isclose(actual, value, atol=1e-10, rtol=0)
            else:
                matches = actual == value
            if not matches:
                raise ValueError(
                    f"summary {stored['height']}/{metric}/{key}: archived={actual}, recomputed={value}"
                )
        summaries.append(
            [
                stored["height"],
                metric,
                derived["fixed"],
                derived["auto"],
                derived["fixed_minus_auto"],
                derived["ci025"],
                derived["ci975"],
                derived["n_fixed_gt_auto"],
                derived["instances"],
                derived["seed_clusters"],
                draws_count,
                rng_seed,
                "ok",
            ]
        )

    if out_path is not None:
        out_path = Path(out_path)
        write(
            out_path,
            "tree h strategy ref pairs wt wp pt bias f1 sites rf splits status",
            recomputed,
        )
        write(
            out_path.with_name(out_path.stem + "_summary.tsv"),
            "height metric fixed auto fixed_minus_auto ci025 ci975 n_fixed_gt_auto instances seed_clusters bootstrap_draws rng_seed status",
            summaries,
        )
    return recomputed, summaries


def verify_frozen_v2_results(folder, out_path=None):
    """Independently recompute and verify a completed v2 frozen panel from pairs/distances/truth."""
    from bench_validation import canonical_digest, validate_frozen_config

    folder = Path(folder).resolve()
    config = validate_frozen_config(folder / "frozen_plan.json", check_environment=False)
    design = config["design"]
    run_plan = json.loads((folder / "run_plan.json").read_text())
    if run_plan.get("integrity_sha256") != canonical_digest(run_plan):
        raise ValueError("run_plan.json integrity hash mismatch")
    if run_plan.get("frozen_plan_integrity_sha256") != config["integrity_sha256"]:
        raise ValueError("run_plan.json does not match frozen_plan.json")
    blind_manifest = json.loads((folder / "blind_manifest.json").read_text())
    if blind_manifest.get("integrity_sha256") != canonical_digest(blind_manifest):
        raise ValueError("blind_manifest.json integrity hash mismatch")
    if blind_manifest.get("run_plan_integrity_sha256") != run_plan["integrity_sha256"]:
        raise ValueError("blind_manifest.json does not match run_plan.json")
    for name, expected_sha in blind_manifest["sha256"].items():
        if digest(folder / name) != expected_sha:
            raise ValueError(f"blind_manifest digest mismatch: {name}")

    taxa = design["taxa"]
    names = [f"sp{i:02d}" for i in range(taxa)]
    expected_pairs = set(itertools.combinations(names, 2))
    instances = {
        f"s{s}_h{h:g}": (s, h)
        for s in sorted(design["seeds"])
        for h in sorted(design["heights"])
    }
    selected = run_plan["selected"]
    _require_keys(selected.keys(), instances.keys(), "run_plan selected instances")

    dist_rows = list(records(folder / "distances.tsv"))
    lookup, _ = validate_tree_distance_rows(dist_rows, names)

    pair_rows = list(records(folder / "pairs.tsv"))
    validate_star_pair_distances(pair_rows, lookup)
    by_tree = defaultdict(list)
    for row in pair_rows:
        by_tree[row["tree"]].append(row)
    _require_keys(by_tree.keys(), instances.keys(), "pairs.tsv instances")

    stored_per_tree = {
        (r["tree"], r["strategy"]): r for r in records(folder / "per_tree.tsv")
    }
    stored_summary = {
        (r["height"], r["baseline"]): r for r in records(folder / "summary.tsv")
    }

    recomputed_rows = []
    results = defaultdict(dict)
    for tree in sorted(instances):
        truth_nwk = folder / "truth" / tree / "truth.nwk"
        if not truth_nwk.is_file():
            raise ValueError(f"{tree}: missing truth.nwk")
        truth_tree = Phylo.read(truth_nwk, "newick")
        groups = _star_groups(tree, by_tree[tree], names, expected_pairs)
        _require_keys(groups.keys(), set(selected[tree].items()), f"{tree}/pairs.tsv strategies")

        for (strategy, ref), pairs in sorted(groups.items()):
            score = _score_star(tree, strategy, ref, pairs)
            w_matrix = {
                pair: (int(row["pred"]), None, _number(row["W"]))
                for pair, row in pairs.items()
            }
            nj = infer(names, w_matrix)
            rf_val = rf(truth_tree, nj) if nj is not None else None
            splits_n = int(round((taxa - 3) * rf_val)) if rf_val is not None else None
            score["rf"] = rf_val
            score["splits"] = splits_n
            score["rf_nonzero"] = int(rf_val > 0) if rf_val is not None else None
            results[tree][strategy] = score

            stored = stored_per_tree.get((tree, strategy))
            if stored is None:
                raise ValueError(f"{tree}/{strategy}: missing from per_tree.tsv")
            if stored["reference"] != ref or stored["status"] != score["status"]:
                raise ValueError(f"{tree}/{strategy}: reference or status mismatch")
            for key in ("mae_W_T", "bias_W_T", "mae_W_P", "bias_W_P", "mae_P_T", "mean_f1", "direct_f1", "mean_sites", "rf"):
                if not _equal(_number(stored[key]), score[key]):
                    raise ValueError(
                        f"{tree}/{strategy}/{key}: stored={stored[key]} != recomputed={score[key]}"
                    )
            if stored["splits"] != ("NA" if splits_n is None else str(splits_n)):
                raise ValueError(f"{tree}/{strategy}/splits mismatch")
            recomputed_rows.append(
                [
                    tree,
                    instances[tree][1],
                    strategy,
                    ref,
                    score["pairs"],
                    score["valid_pairs"],
                    score["mae_W_T"],
                    score["bias_W_T"],
                    score["mae_W_P"],
                    score["bias_W_P"],
                    score["mae_P_T"],
                    score["mean_f1"],
                    score["direct_f1"],
                    score["mean_sites"],
                    rf_val,
                    splits_n,
                    score["status"],
                ]
            )

    seeds_map = {tree: s for tree, (s, _) in instances.items()}
    baselines = [s for s in design["strategies"] if s != "auto15"] or ["auto15"]
    rng_seed = int(design["statistics"]["bootstrap_seed"])
    n_replicates = int(design["statistics"]["bootstrap_replicates"])
    recomputed_summary = []
    for baseline in baselines:
        strat_list = ("random1", "random2", "random3") if baseline == "random3" else (baseline,)
        controls = {
            tree: _aggregate_stars([results[tree][s] for s in strat_list])
            for tree in instances
        }
        paired = "auto15" in design["strategies"] and baseline != "auto15"
        for height in [*sorted(design["heights"]), "all"]:
            subset = {t: v for t, v in controls.items() if height == "all" or instances[t][1] == height}
            auto_sub = {t: results[t]["auto15"] for t in subset} if paired else {}
            row = _dev_summary(height, baseline, subset, auto_sub, seeds_map)
            if row.get("status") == "development" and (rng_seed != 7554 or n_replicates != 20000):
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
            h_key = "all" if height == "all" else f"{height:g}"
            stored = stored_summary.get((h_key, baseline))
            if stored is None:
                raise ValueError(f"summary.tsv missing ({h_key}, {baseline})")
            for key in (
                "base_minus_auto",
                "relative_reduction",
                "relative_reduction_W_P",
                "ci95_low",
                "ci95_high",
                "base_mae_W_T",
                "auto_mae_W_T",
                "base_mean_f1",
                "auto_mean_f1",
                "base_mean_sites",
                "auto_mean_sites",
            ):
                if not _equal(_number(stored[key]), row.get(key)):
                    raise ValueError(
                        f"summary ({h_key}, {baseline})/{key}: stored={stored[key]} != recomputed={row.get(key)}"
                    )
            recomputed_summary.append(
                [
                    h_key,
                    baseline,
                    row.get("candidate"),
                    row.get("instances"),
                    row.get("paired_seeds"),
                    row.get("base_minus_auto"),
                    row.get("relative_reduction"),
                    row.get("ci95_low"),
                    row.get("ci95_high"),
                    row.get("wins"),
                    row.get("ties"),
                    row.get("losses"),
                    "ok",
                ]
            )

    if out_path is not None:
        out_path = Path(out_path)
        write(
            out_path,
            "tree height strategy ref pairs valid_pairs mae_W_T bias_W_T mae_W_P bias_W_P "
            "mae_P_T mean_f1 direct_f1 mean_sites rf splits status",
            recomputed_rows,
        )
        write(
            out_path.with_name(out_path.stem + "_summary.tsv"),
            "height baseline candidate instances paired_seeds base_minus_auto relative_reduction "
            "ci95_low ci95_high wins ties losses status",
            recomputed_summary,
        )
    return recomputed_rows, recomputed_summary


def real(folder, lines):
    logs = folder / "logs"
    bad = {x["id"] for x in records(folder / "errors.tsv")}
    success = {
        x["id"]
        for x in records(folder / "runs.tsv")
        if x["status"] in ("ok", "no_hits")
    } - bad
    alignment = logs / "real_mafft.out"
    if (
        "real_mafft" not in success
        or not alignment.exists()
        or not alignment.stat().st_size
    ):
        return
    rows = read(alignment)
    names = sorted(rows)
    baseline = matrices(rows)
    nj = infer(names, baseline)
    if nj is None:
        return
    Phylo.write(nj, folder / "mafft.nwk", "newick")
    summary = []
    distances = []
    loo = []
    for r in names:
        msa = read(folder / f"single.{r}.fa")
        for q in names:
            if q == r:
                continue
            path = logs / f"single.{r}.{q}.msa"
            if f"single.{r}.{q}" in success and path.exists() and path.stat().st_size:
                msa[q] = read(path)[r]
        if set(msa) != set(names):
            summary.append([r, len(msa), None, None, None, None])
            continue
        dm = matrices(msa)
        if len(names) > 4:
            for omit in names:
                if r == omit:
                    continue
                subset = [name for name in names if name != omit]
                x, y = [
                    {k: v for k, v in source.items() if omit not in k}
                    for source in (dm, baseline)
                ]
                a, b = infer(subset, x), infer(subset, y)
                vals = [
                    abs(v[2] - y[k][2])
                    for k, v in x.items()
                    if v[2] is not None and y[k][2] is not None
                ]
                loo.append(
                    [
                        r,
                        omit,
                        len(vals),
                        rf(a, b) if a and b else None,
                        mean(vals) if vals else None,
                    ]
                )
        tree = infer(names, dm)
        if tree:
            Phylo.write(tree, folder / f"{r}.nwk", "newick")
        diff = []
        for k, (n, p, d) in dm.items():
            b = baseline[k][2]
            delta = d - b if d is not None and b is not None else None
            if delta is not None:
                diff.append(abs(delta))
            distances.append([r, *k, n, p, d, b, delta])
        all_sites = sum(all(c in "ACGT" for c in col) for col in zip(*msa.values()))
        summary.append(
            [
                r,
                len(msa),
                len(msa[r]),
                all_sites,
                rf(nj, tree) if tree else None,
                mean(diff) if diff else None,
            ]
        )
    write(
        folder / "reference.tsv",
        "ref taxa columns complete_columns rf_vs_mafft mae_vs_mafft",
        summary,
    )
    write(folder / "distances.tsv", "ref a b sites p jc mafft_jc delta", distances)
    write(
        folder / "leave_one_out.tsv", "ref removed pairs rf_vs_mafft mae_vs_mafft", loo
    )
    lines.append(
        "骨架敏感性结果见 [reference.tsv](reference.tsv)。MAFFT 使用单拷贝化且未经投影的输入。RF 与距离差衡量方法间一致性。"
    )
    for mode in ["single", "raw"]:
        rows = [
            r
            for r in records(folder / "pairs.tsv")
            if r["mode"] == mode and r["mask"] == "all"
        ]
        if rows:
            lines.append(
                f"{mode} 有 {len(rows)} 个方向可评分，参考有效覆盖率中位数 {median(float(r['coverage']) for r in rows):.4%}。"
            )
    for area in ["SC", "IR"]:
        values = [
            float(r["f1"])
            for r in records(folder / "transforms.tsv")
            if r["region"] == area
        ]
        if values:
            lines.append(
                f"{area} 变换测试完成 {len(values)} 项，最低 F1 为 {min(values):.6f}。"
            )


def merge_real(folder, retries):
    """Audit first successful outputs, keeping all attempts in their original folders."""
    ir = {
        r["id"]: tuple(int(r[k]) for k in ("kept_start", "removed_start", "length"))
        for r in records(folder / "ir.tsv")
    }
    sources = {}

    def signature(path):
        config = json.loads((path / "config.json").read_text())
        return (
            json.loads((path / "inputs.json").read_text()),
            (path / "ir.tsv").read_text(),
            config["sha256"][config["args"]["wga"]],
        )

    attempts = []
    for path in [folder, *retries]:
        if signature(path) != signature(folder):
            raise ValueError(f"incompatible inputs or binary in {path}")
        invalid = {r["id"] for r in records(path / "errors.tsv")}
        for row in records(path / "runs.tsv"):
            attempts.append(
                [
                    path.name,
                    row["id"],
                    "validation_error" if row["id"] in invalid else row["status"],
                    row["wall_s"],
                ]
            )
            if row["status"] in ("ok", "no_hits") and row["id"] not in invalid:
                sources.setdefault(row["id"], path)
    write(folder / "attempts.tsv", "run id status wall_s", attempts)
    merged = []
    for r, (a, b, n) in ir.items():
        for q in ir:
            if r == q:
                continue
            groups = {}
            for mode in ["single", "raw"]:
                tag = f"{mode}.{r}.{q}"
                path = sources.get(tag)
                if not path:
                    continue
                _, msa = Run.validate_pair(
                    path / "logs" / f"{tag}.out",
                    path / "logs" / f"{tag}.msa",
                    path / f"{mode}.{r}.fa",
                    path / f"{mode}.{q}.fa",
                    tag,
                    mode == "raw",
                )
                ref = read(path / f"{mode}.{r}.fa")[r]
                x = msa[r]
                if mode == "raw":
                    groups["dual"] = distance(ref, x)[2]
                    ref, x = [s[:b] + s[b + n :] for s in [ref, x]]
                groups[mode] = distance(ref, x)[2]

            def delta(i, j, groups=groups):
                return (
                    groups[i] - groups[j]
                    if groups.get(i) is not None and groups.get(j) is not None
                    else None
                )

            merged.append(
                [
                    r,
                    q,
                    sources.get(f"raw.{r}.{q}"),
                    groups.get("single"),
                    groups.get("raw"),
                    groups.get("dual"),
                    delta("raw", "single"),
                    delta("dual", "raw"),
                ]
            )
    write(
        folder / "ir_effects.tsv",
        "ref qry raw_run single_jc masked_jc dual_jc path_change repeat_weight",
        merged,
    )
    gene_rows = []
    for path in [folder, *retries]:
        for row in records(path / "genes.tsv"):
            if sources.get("raw." + row["ref"] + "." + row["qry"]) == path:
                gene_rows.append(row)
    if gene_rows:
        write(
            folder / "genes_merged.tsv",
            " ".join(gene_rows[0]),
            (r.values() for r in gene_rows),
        )
    transforms = []
    for tag, path in sources.items():
        if not tag.startswith("transform."):
            continue
        name, k, rev = tag[len("transform.") :].rsplit(".", 2)
        a, b, n = ir[name]
        ref = path / f"raw.{name}.fa"
        size = len(read(ref)[name])
        result, _ = Run.validate_pair(
            path / "logs" / f"{tag}.out", None, ref, path / f"{tag}.fa", tag, True
        )
        counts = [[0, 0, 0], [0, 0, 0]]
        for _, _, x, st, y in result["aligned"]:
            z = (int(k) + (-1 - y if int(rev) else y)) % size
            same = st == ("-" if int(rev) else "+")
            repeated = a <= x < a + n or b <= x < b + n
            c = counts[int(repeated)]
            c[0] += 1
            c[1] += same and x == z
            c[2] += repeated and not same and z == a + b + n - 1 - x
        for region, (p, tp, mirror), total in zip(
            ["SC", "IR"], counts, [size - 2 * n, 2 * n]
        ):
            transforms.append(
                [
                    tag,
                    region,
                    p,
                    total,
                    tp,
                    mirror,
                    2 * tp / (p + total),
                    2 * (tp + mirror) / (p + total),
                ]
            )
    write(
        folder / "transform_audit.tsv",
        "id region pred truth tp mirror strict_f1 mirror_allowed_f1",
        transforms,
    )
    lines = [
        f"完成双 IR {sum(x[2] is not None for x in merged)}/{len(merged)} 个方向，变换 {len(transforms) // 2}/{7 * len(ir)} 项。"
    ]
    for region in ["SC", "IR"]:
        scores = [r[6] for r in transforms if r[1] == region]
        if scores:
            lines.append(f"{region} 在可评分变换中的最低严格 F1 为 {min(scores):.6f}。")
    for i, key in [
        (6, "单 IR 输入与双 IR 比对后遮去一份 IR"),
        (7, "双 IR 计两份与计一份"),
    ]:
        values = [abs(x[i]) for x in merged if x[i] is not None]
        if values:
            lines.append(
                f"{key}的 JC 绝对差均值为 {mean(values):.8f}，最大值 {max(values):.8f}。"
            )
    for kind in ["CDS", "tRNA", "rRNA"]:
        valid = [r for r in gene_rows if r["type"] == kind and r["status"] == "unique"]
        if valid:
            lines.append(
                f"{kind} 共 {len(valid)} 项单拷贝注释比较，目标区间和链向一致的碱基占 {sum(int(r['correct']) for r in valid) / sum(int(r['length']) for r in valid):.4%}。"
            )
    (folder / "merged.md").write_text("\n\n".join(lines) + "\n")


def trees(folder, lines):
    source_rows = list(records(folder / "distances.tsv"))
    if not source_rows:
        return
    tree_labels = sorted({row["tree"] for row in source_rows})
    declared = {}
    for label in tree_labels:
        raw = folder / label / "raw.fa"
        if raw.is_file():
            declared[label] = set(read(raw))
    lookup, expected_by_tree = validate_tree_distance_rows(source_rows, declared or None)
    methods_by_tree = defaultdict(set)
    for tree, _a, _b in lookup:
        methods_by_tree[tree].update(lookup[tree, _a, _b])
    errors = defaultdict(list)
    effect_rows = []
    for tree, expected_pairs in sorted(expected_by_tree.items()):
        methods = methods_by_tree[tree]
        for method, baseline in tree_method_comparisons(methods):
            deltas = []
            for a, b in sorted(expected_pairs):
                values = lookup[tree, a, b]
                left, right = values[method], values[baseline]
                if left is not None and right is not None:
                    deltas.append(left - right)
            complete = len(deltas) == len(expected_pairs)
            effect_rows.append(
                [
                    tree,
                    method,
                    baseline,
                    len(expected_pairs),
                    len(deltas),
                    "ok" if complete else "incomplete_jc",
                    mean(deltas) if complete else None,
                    mean(map(abs, deltas)) if complete else None,
                ]
            )
            if complete:
                errors[tree, method, baseline] = deltas
    write(
        folder / "effects.tsv",
        "tree method baseline pairs valid_pairs status bias mae",
        effect_rows,
    )
    groups = defaultdict(list)
    for (tree, a, b), v in errors.items():
        groups[tree.split("_h")[-1], a, b].append(mean(map(abs, v)))
    write(
        folder / "intervals.tsv",
        "height method baseline trees mae lo hi",
        ([*k, *summarize(v)] for k, v in sorted(groups.items())),
    )
    from bench_validation import write_paired_effects

    write_paired_effects(
        folder / "effects.tsv", folder / "paired_effects.tsv", replicates=20000, seed=7554
    )
    if (folder / "star_pairs.tsv").is_file():
        validate_star_pair_distances(
            list(records(folder / "star_pairs.tsv")), lookup
        )
        rescored = recompute_star_pairs(folder)
        from_effects = {
            (row[0], row[1]): {
                "status": row[5],
                "bias": row[6],
                "mae": row[7],
            }
            for row in effect_rows
            if row[1].startswith("W_raw_") and row[2] == "T"
        }
        for row in rescored:
            if row[6] != "ok" or row[1] not in ("fixed", "auto15"):
                continue
            method = "W_raw_fixed" if row[1] == "fixed" else "W_raw_auto"
            key = (row[0], row[1])
            previous = from_effects.get((row[0], method))
            if previous is None or previous["status"] != "ok":
                raise ValueError(f"{key}: independent star rescoring has no complete W-vs-T summary")
            if not (
                np.isclose(float(previous["bias"]), row[7], atol=1e-12, rtol=0)
                and np.isclose(float(previous["mae"]), row[8], atol=1e-12, rtol=0)
            ):
                raise ValueError(f"{key}: star-pair recomputation disagrees with distance table")
        lines.append(
            "自动/固定星形逐对分母与 T/P/W 指标已独立复算，结果见 [star_recomputed.tsv](star_recomputed.tsv)。"
        )
    lines.append(
        "逐树分解见 [effects.tsv](effects.tsv)；同种子跨树高聚类配对区间见 [paired_effects.tsv](paired_effects.tsv)。"
    )
    for row in records(folder / "trees.tsv"):
        if row["method"] in ("T", "D") or row["method"].startswith("W_raw_"):
            lines.append(
                f"{row['tree']} {row['method']} 的 RF 为 {row['rf']}，与真值列的 JC 距离 MAE 为 {row['mae']}。"
            )


def stress(folder, lines):
    groups = defaultdict(list)
    src = folder / "rescored.tsv"
    for r in records(src if src.exists() else folder / "stress.tsv"):
        groups[r["case"]].append(r)
    rows = []
    for name, tests in sorted(groups.items()):
        values = [float(r["recall"]) for r in tests if r["recall"] != "NA"]
        events = [int(r["event_hit"]) for r in tests if r["event_hit"] != "NA"]
        f1 = [float(r["event_f1"]) for r in tests if r.get("event_f1", "NA") != "NA"]
        seeds = [int(r["seed9"]) for r in tests if int(r["length"]) >= 9]
        rows.append(
            [
                name,
                len(tests),
                *summarize(values),
                mean(events) if events else None,
                mean(f1) if f1 else None,
                mean(seeds) if seeds else None,
                seeds.count(0) if seeds else None,
            ]
        )
        if name.startswith("neg_"):
            fp = sum(int(r["fp_bp"]) > 0 for r in tests)
            upper = (
                f"，单侧 95% 二项上限 {1 - 0.05 ** (1 / len(tests)):.2%}"
                if not fp
                else ""
            )
            lines.append(f"{name} 有 {fp}/{len(tests)} 对涉及无关碱基{upper}。")
    write(
        folder / "cases.tsv",
        "case scored valid_replicates mean_recall lo hi event_recall event_f1 mean_seed9 zero_seed9",
        rows,
    )
    intervals = sorted(
        records(folder / "intervals_stress.tsv"),
        key=lambda r: (-int(r["length"]), r["case"], r["seed"]),
    )
    if intervals:
        write(
            folder / "worst.tsv",
            "seed case reason start end length",
            (r.values() for r in intervals[:10]),
        )
        lines.append("最长的十个连续漏配或误配区间见 [worst.tsv](worst.tsv)。")


def report(folder):
    lines = ["# 比对评测记录"]
    if (folder / "strict.tsv").exists():
        rows = list(records(folder / "strict.tsv"))
        for k in ["0", "2", "10"]:
            values = [
                float(r["strict_evt"])
                for r in rows
                if r["tolerance"] == k and r["strict_evt"] != "NA"
            ]
            if values:
                lines.append(
                    f"双轴容差 {k} bp，{len(values)} 个样本的事件 F1 宏平均为 {mean(values):.5f}。"
                )
    else:
        args = json.loads((folder / "config.json").read_text())["args"]
        runs = list(records(folder / "runs.tsv"))
        planned = list(records(folder / "manifest.tsv"))
        counts = Counter(r["status"] for r in runs)
        errors = list(records(folder / "errors.tsv"))
        if errors:
            lines.append(
                f"进程返回后有 {len(errors)} 项输出未通过校验，见 [errors.tsv](errors.tsv)。"
            )
        lines.append(
            f"面板 `{args['panel']}`，quick={args['quick']}，并发 {args['jobs']}，登记 {len(planned)} 次，已返回 {len(runs)} 次。"
        )
        lines.append("，".join(f"{k} {v}" for k, v in sorted(counts.items())))
        if args["panel"] == "tree":
            if args.get("star_only"):
                _dev_stars(folder, args, runs, planned, errors, lines)
            else:
                trees(folder, lines)
        if args["panel"] == "real":
            real(folder, lines)
        if args["panel"] in ("stress", "refine"):
            stress(folder, lines)
        if args["panel"] == "scale":
            lines.append("各配置的耗时、峰值内存和加速比见 [scale.tsv](scale.tsv)。")
        if args["panel"] == "batch":
            lines.append(
                "固定核数下的有效吞吐量见 [batch.tsv](batch.tsv)，选骨架成本见 [backbones.tsv](backbones.tsv)。"
            )
        lines.append("## 耗时最长的已完成任务")
        for r in sorted(
            [r for r in runs if r["status"] in ("ok", "no_hits")],
            key=lambda r: -float(r["wall_s"]),
        )[:10]:
            detail = f"`{r['id']}` 用时 {float(r['wall_s']):.3f} 秒"
            if r["extended"] != "NA":
                detail += f"，延伸 {r['extended']} 次"
            lines.append(detail + "。")
    (folder / "report.md").write_text("\n\n".join(lines) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folders", nargs="+", type=Path)
    parser.add_argument("--merge-real", action="store_true")
    parser.add_argument("--rescore-stress", action="store_true")
    parser.add_argument(
        "--verify-legacy-star",
        action="store_true",
        help="independently recompute archived v1.4 per-pair and summary results",
    )
    parser.add_argument(
        "--verify-frozen",
        action="store_true",
        help="independently verify and recompute a v2 frozen panel from pairs/distances/truth",
    )
    parser.add_argument("--out", type=Path, help="output TSV path for verification commands")
    args = parser.parse_args()
    if args.verify_legacy_star and args.verify_frozen:
        parser.error("choose only one of --verify-legacy-star or --verify-frozen")
    if args.verify_legacy_star:
        if len(args.folders) != 1 or args.out is None:
            parser.error("--verify-legacy-star requires one result directory and --out TSV")
        per_tree, summary = verify_legacy_star_results(args.folders[0], args.out)
        print(
            f"Verified {len(per_tree)} per-tree strategy rows and "
            f"{len(summary)} summary rows; wrote {args.out} and "
            f"{args.out.with_name(args.out.stem + '_summary.tsv')}"
        )
        raise SystemExit(0)
    if args.verify_frozen:
        if len(args.folders) != 1 or args.out is None:
            parser.error("--verify-frozen requires one v2 run directory and --out TSV")
        per_tree, summary = verify_frozen_v2_results(args.folders[0], args.out)
        print(
            f"Verified v2 frozen panel: {len(per_tree)} per-tree strategy rows and "
            f"{len(summary)} summary rows; wrote {args.out} and "
            f"{args.out.with_name(args.out.stem + '_summary.tsv')}"
        )
        raise SystemExit(0)
    if args.out:
        parser.error("--out is only used with --verify-legacy-star or --verify-frozen")
    if args.rescore_stress:
        from bench_stress import rescore

        for path in args.folders:
            rescore(path)
    for path in args.folders:
        report(path)
    if args.merge_real:
        merge_real(args.folders[0], args.folders[1:])
