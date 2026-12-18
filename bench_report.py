"""Rebuild a report using archived benchmark outputs, without rerunning alignment."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, median

import numpy as np
from bench_suite import Run, read
from bench_tree import distance, infer, matrices, rf
from Bio import Phylo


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
    lookup = defaultdict(dict)
    for row in records(folder / "distances.tsv"):
        if row["jc"] != "NA":
            lookup[row["tree"], row["a"], row["b"]][row["method"]] = float(row["jc"])
    errors = defaultdict(list)
    for (tree, i, j), values in lookup.items():
        for a, b in [
            ("P_sp00", "T"),
            ("W_raw_sp00", "P_sp00"),
            ("D", "T"),
            ("W_raw_sp00", "T"),
            ("W_single", "P_single"),
            ("MAFFT_projected", "P_single"),
            ("MAFFT_single", "T_single"),
            ("P_single", "T_single"),
            ("T_single", "T"),
        ]:
            if a in values and b in values:
                errors[tree, a, b].append(values[a] - values[b])
    write(
        folder / "effects.tsv",
        "tree method baseline pairs bias mae",
        (
            [*key, len(v), mean(v), mean(map(abs, v))]
            for key, v in sorted(errors.items())
        ),
    )
    groups = defaultdict(list)
    for (tree, a, b), v in errors.items():
        groups[tree.split("_h")[-1], a, b].append(mean(map(abs, v)))
    write(
        folder / "intervals.tsv",
        "height method baseline trees mae lo hi",
        ([*k, *summarize(v)] for k, v in sorted(groups.items())),
    )
    lines.append(
        "逐树分解见 [effects.tsv](effects.tsv)。区间按整棵树重采样，单棵树不估计置信区间。"
    )
    for row in records(folder / "trees.tsv"):
        if row["method"] in ("T", "D", "W_raw_sp00"):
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
            lines.append(
                f"`{r['id']}` 用时 {float(r['wall_s']):.3f} 秒，延伸 {r['extended']} 次。"
            )
    (folder / "report.md").write_text("\n\n".join(lines) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folders", nargs="+", type=Path)
    parser.add_argument("--merge-real", action="store_true")
    parser.add_argument("--rescore-stress", action="store_true")
    args = parser.parse_args()
    if args.rescore_stress:
        from bench_stress import rescore

        for path in args.folders:
            rescore(path)
    for path in args.folders:
        report(path)
    if args.merge_real:
        merge_real(args.folders[0], args.folders[1:])
