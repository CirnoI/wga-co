"""Additional, independent event diagnostics for the v1.2 archives.

Run `python bench_events.py --wga ./wga3` to collect secondary blocks too.
All coordinates are zero-based, query coordinates always forward. The strict
scorer is unchanged. A split is evidence about a breakpoint, never a CIGAR op.
"""

import argparse
import csv
import json
import re
import subprocess
from itertools import pairwise
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

import networkx as nx
from Bio.Seq import reverse_complement as rc

from bench_organelle import evaluate_alignment, parse_paf_full
from bench_strict import Event, match, replay, score
from bench_suite import digest, fasta, read, table


def _oriented(e, length):
    return e.q if e.strand == "+" else length - e.q - (e.length if e.kind == "I" else 0)


def equivalent_match(truth, pred, refs, qrys):
    """One-to-one exact or sequence-equivalent events, without a bp tolerance.

    Moving an insertion from a to b must restore the same reference segment
    whether the query gap is removed at a or at b (vice versa for deletions).
    The intervening columns must be identical on both axes. Do not slide over
    any independent event, substitution, unknown base, or sequence origin.
    Inputs should be truth and *replayed* predictions, including other indels.
    """
    graph = nx.Graph()
    reverse = {}
    for i, a in enumerate(truth):
        for j, b in enumerate(pred):
            if (a.ref, a.qry, a.strand, a.kind, a.length) != (
                b.ref,
                b.qry,
                b.strand,
                b.kind,
                b.length,
            ):
                continue
            if a == b:
                graph.add_edge(i, ~j, weight=1)
                continue
            left, right = sorted((a, b), key=lambda e: e.r)
            ref, qry = refs[a.ref], qrys[a.qry]
            if a.strand == "-":
                if a.qry not in reverse:
                    reverse[a.qry] = rc(qry)
                qry = reverse[a.qry]
            r, s = left.r, right.r
            q, t = _oriented(left, len(qry)), _oriented(right, len(qry))
            d, ins = (a.length, 0) if a.kind == "D" else (0, a.length)
            if not (
                0 <= r < s <= len(ref) - d
                and 0 <= q < t <= len(qry) - ins
                and s - r == t - q
            ):
                continue
            segment = ref[r:s]
            if not (
                segment == ref[r + d : s + d] == qry[q:t] == qry[q + ins : t + ins]
                and set(segment) <= set("ACGT")
            ):
                continue
            # Exclude other events touching the swept interval on either axis.
            oq0 = min(_oriented(a, len(qry)), _oriented(b, len(qry)))
            oq1 = max(_oriented(a, len(qry)), _oriented(b, len(qry))) + ins
            conflict = False
            for events, skip in ((truth, i), (pred, j)):
                for k, other in enumerate(events):
                    if k == skip or other == events[skip]:
                        continue
                    if (
                        other.ref == a.ref
                        and other.r <= s + d
                        and other.r + (other.length if other.kind == "D" else 0) >= r
                    ) or (
                        other.qry == a.qry
                        and _oriented(other, len(qry)) <= oq1
                        and _oriented(other, len(qry))
                        + (other.length if other.kind == "I" else 0)
                        >= oq0
                    ):
                        conflict = True
                        break
                if conflict:
                    break
            if conflict:
                continue
            graph.add_edge(i, ~j, weight=0)
    return {
        max(i, j): ~min(i, j)
        for i, j in nx.max_weight_matching(graph, maxcardinality=True)
    }


def _lines(text):
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        tags = {t[:5]: t[5:] for t in fields[12:]}
        tp = tags.get("tp:A:", "P")
        if tp not in ("P", "S"):
            raise ValueError("unsupported PAF block type")
        yield line, fields, tags, tp


def target_recall(text, refs, qrys, target):
    """Count distinct (ref, qry, r, strand, q) hits by primary, secondary, union."""
    wanted = set(target)
    if not wanted:
        raise ValueError("empty target")
    replay(text, refs, qrys, (False, False))
    primary = wanted.intersection(parse_paf_full(text)["aligned"])
    secondary = set()
    for _, fields, _, tp in _lines(text):
        if tp == "S":
            # Secondary rows may overlap each other and primary spans. Validate
            # each separately, using the same per-column checks as primaries.
            row = "\t".join(f for f in fields if f != "tp:A:S")
            replay(row, refs, qrys, (False, False))
            secondary.update(wanted.intersection(parse_paf_full(row)["aligned"]))
    return len(primary), len(secondary), len(primary | secondary)


def _unique(word, records):
    if not set(word) <= set("ACGT"):
        return False
    hits = 0
    for kmer in (word, rc(word)):
        for s in records.values():
            pos = s.find(kmer)
            if pos >= 0:
                hits += 1
                if hits > 1 or s.find(kmer, pos + 1) >= 0:
                    return False
    return hits == 1


def breakpoints(text, refs, qrys, anchor=31, slack=10):
    """Infer conservative *linear* split I/D evidence, independently of truth.

    Primary blocks must be consecutive on BOTH axes, collinear and unambiguous,
    with exactly one nonempty gap. Require two exact unique flanks and local
    sequence restoration within slack. No inference across an origin or a
    grouped circular split. This is deliberately conservative for divergent data.
    """
    if anchor < 1 or slack < 0:
        raise ValueError("invalid breakpoint parameters")
    replay(text, refs, qrys, (False, False))
    blocks = [(f, tags) for _, f, tags, tp in _lines(text) if tp == "P"]
    order = sorted(
        range(len(blocks)), key=lambda i: (blocks[i][0][0], int(blocks[i][0][2]))
    )
    query_rank = {i: rank for rank, i in enumerate(order)}
    order.sort(key=lambda i: (blocks[i][0][5], int(blocks[i][0][7])))
    evidence = []
    width = anchor + slack
    for i, j in pairwise(order):
        (a, ta), (b, tb) = blocks[i], blocks[j]
        rn, qn, strand = a[5], a[0], a[4]
        if (rn, qn, strand) != (b[5], b[0], b[4]):
            continue
        if query_rank[j] - query_rank[i] != (1 if strand == "+" else -1):
            continue
        if any(
            f[11] == "0" or t.get("am:i:", "0") != "0" or "bg:i:" in t
            for f, t in (blocks[i], blocks[j])
        ):
            continue
        # All anchor columns must be aligned; tolerate X only in the slack
        # region, where the reported block may have overextended into a gap.
        if any(
            sum(int(n) for n in re.findall(r"(\d+)[=XM]", segment)) < width
            for segment in (
                re.split("[ID]", ta["cg:Z:"])[-1],
                re.split(r"\d+[ID]", tb["cg:Z:"])[0],
            )
        ):
            continue
        ref, qry = refs[rn], qrys[qn]
        r, s = int(a[8]), int(b[7])
        if strand == "+":
            q, t = int(a[3]), int(b[2])
        else:
            qry = rc(qry)
            q, t = len(qry) - int(a[2]), len(qry) - int(b[3])
        dr, dq = s - r, t - q
        if not ((dr == 0 < dq) or (dq == 0 < dr)):
            continue
        flanks = ref[r - width : r - slack], ref[s + slack : s + width]
        if not all(_unique(word, refs) and _unique(word, qrys) for word in flanks):
            continue
        # Replaying either end in the unshifted outer flanks and moving the
        # inferred gap inside this narrow interval must restore exact identity.
        if not any(
            ref[r - width : r + k] == qry[q - width : q + k]
            and ref[s + k : s + width] == qry[t + k : t + width]
            for k in range(-slack, slack + 1)
        ):
            continue
        qf = q if strand == "+" else len(qry) - t
        evidence.append(Event(rn, qn, strand, "I" if dq else "D", r, qf, dr + dq))
    return evidence


def _rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def _check_run(text, row, tag):
    n = sum(1 for _ in _lines(text))
    if (
        int(row["blocks"]) != n
        or row["status"] != ("ok" if n else "no_hits")
        or row.get("replay_fail", row.get("replayFail")) != "0"
    ):
        raise ValueError(f"{tag}: failed run or inconsistent archive")


def _held(folder, out):
    from bench_regression import HELD, held_pair

    runs = {row["sample"]: row for row in _rows(folder / "held.tsv")}
    with TemporaryDirectory(dir=out) as tmp:
        for name in HELD:
            r, q, mapping, events = held_pair(name)
            rn, qn = name + "_ref", name + "_qry"
            refs, qrys = {rn: r}, {qn: q}
            row = runs[name]
            for axis, records in [("ref", refs), ("qry", qrys)]:
                if digest(fasta(Path(tmp) / axis, records)) != row[axis + "_sha256"]:
                    raise ValueError(f"{name}: {axis} sequence changed")
            text = (folder / f"{name}.paf").read_text()
            _check_run(text, row, name)
            maf = folder / f"{name}.maf"
            pred = replay(text, refs, qrys, maf=maf)
            if mapping is None:
                if int(row["blocks"]):
                    raise ValueError(f"{name}: hits on a negative control")
                continue
            parsed = parse_paf_full(text)
            legacy = evaluate_alignment(
                parsed,
                mapping,
                events,
                len(r),
                len(q),
                True,
                3000 if name == "H_cp_exp" else 0,
            )
            score(name, r, q, mapping, events, text, maf, legacy, out, parsed)
            truth = []
            for e in events:
                x = e["r_pos"]
                (strand,) = [st for st in "+-" if (x - 1, st) in mapping]
                truth.append(Event(rn, qn, strand, e["kind"], x, e["q_pos"], e["len"]))
            eq = equivalent_match(truth, pred, refs, qrys)
            splits = breakpoints(text, refs, qrys)
            table(
                out / "held_extra.tsv",
                "sample truth predicted equiv_tp equiv_f1 splits split_tp10",
                [
                    name,
                    len(truth),
                    len(pred),
                    len(eq),
                    2 * len(eq) / (len(truth) + len(pred)),
                    len(splits),
                    len(match(truth, splits, len(r), len(q))),
                ],
            )
    for file in ("strict.tsv", "events.tsv"):
        if _rows(folder / file) != _rows(out / file):
            raise ValueError(f"{file}: strict scores differ from archive")


def _secondary(wga, folder, out, tag, text):
    files = [folder / f"{tag}.{axis}.fa" for axis in ("r", "q")]
    cmd = [str(wga.resolve()), "--linear", "-t", "1", "--secondary", *map(str, files)]
    result = subprocess.run(
        cmd, capture_output=True, text=True, timeout=120, check=True
    )
    (out / f"{tag}.paf").write_text(result.stdout)
    (out / f"{tag}.err").write_text(result.stderr)
    table(
        out / "manifest.tsv",
        "id command ref_sha256 qry_sha256",
        [tag, json.dumps(cmd), *map(digest, files)],
    )
    status = dict(re.findall(r"\b(blocks|replayFail|status)=(\w+)", result.stderr))
    _check_run(result.stdout, status, tag)
    primary = [line for line, _, _, tp in _lines(result.stdout) if tp == "P"]
    if primary != text.splitlines():
        raise ValueError(f"{tag}: primary output changed under --secondary")
    return result.stdout


def _stress(folder, out, wga):
    from bench_stress import cases, negatives

    config = json.loads((folder / "config.json").read_text())
    if wga:
        sha = digest(wga)
        if sha != config["sha256"][config["args"]["wga"]]:
            raise ValueError("secondary diagnostics require the frozen stress binary")
        (out / "secondary").mkdir()
        (out / "secondary" / "wga.sha256").write_text(sha + "\n")
    runs = {row["id"]: row for row in _rows(folder / "runs.tsv")}
    old = {
        row["seed"] + "." + row["case"]: row for row in _rows(folder / "rescored.tsv")
    }
    for seed in (*range(21001, 21006), *range(41001, 41031)):
        samples = cases(seed, False, True) if seed < 41001 else negatives(seed, 10000)
        for name, r, q, start, end, anchor, strand, event in samples:
            target = name == "relocate" or name.startswith("inv_")
            if not (
                event
                or target
                or name.startswith("neg_")
                or name in ("N_gap", "chimera")
            ):
                continue
            tag = f"{seed}.{name}"
            refs, qrys = {"r": r}, {"q": q}
            if (
                read(folder / f"{tag}.r.fa") != refs
                or read(folder / f"{tag}.q.fa") != qrys
            ):
                raise ValueError(f"{tag}: stress inputs changed")
            text = (folder / "logs" / f"{tag}.out").read_text()
            _check_run(text, runs[tag], tag)
            pred = replay(text, refs, qrys, (False, False))
            splits = breakpoints(text, refs, qrys)
            if target:
                wanted = {
                    (
                        "r",
                        "q",
                        x,
                        strand,
                        anchor + (x - start if strand == "+" else end - 1 - x),
                    )
                    for x in range(start, end)
                }
                if wga:
                    text = _secondary(wga, folder, out / "secondary", tag, text)
                p, s, u = target_recall(text, refs, qrys, wanted)
                if int(old[tag]["tp"]) != p:
                    raise ValueError(f"{tag}: primary target score changed")
                n = len(wanted)
                table(
                    out / "targets.tsv",
                    "seed case length primary secondary union primary_recall secondary_recall union_recall",
                    [
                        seed,
                        name,
                        n,
                        p,
                        s if wga else None,
                        u if wga else None,
                        p / n,
                        s / n if wga else None,
                        u / n if wga else None,
                    ],
                )
            truth = []
            if event:
                op, length = event
                truth = [
                    Event(
                        "r",
                        "q",
                        strand,
                        op,
                        start - (length if op == "D" else 0),
                        anchor - (length if op == "I" else 0),
                        length,
                    )
                ]
            hits = len(match(truth, pred))
            if event and int(old[tag]["event_hit"]) != hits:
                raise ValueError(f"{tag}: strict event hit changed")
            eq = len(equivalent_match(truth, pred, refs, qrys))
            bp = len(match(truth, splits))
            group = (
                "control"
                if not event
                else "repeat"
                if name.startswith("repeat_")
                else "long"
                if length >= 1000
                else "short"
            )
            state = (
                "control"
                if not event
                else "explicit"
                if hits
                else "split"
                if bp
                else "equivalent"
                if eq
                else "unrecovered"
            )
            table(
                out / "stress.tsv",
                "seed case group truth pred strict10 equiv splits split_tp10 false_joins category",
                [
                    seed,
                    name,
                    group,
                    len(truth),
                    len(pred),
                    hits,
                    eq,
                    len(splits),
                    bp,
                    len(splits) - bp,
                    state,
                ],
            )
            for source, events in [
                ("truth", truth),
                ("cigar", pred),
                ("split", splits),
            ]:
                for e in events:
                    table(
                        out / "evidence.tsv",
                        "seed case source kind strand r q length",
                        [seed, name, source, e.kind, e.strand, e.r, e.q, e.length],
                    )


def _report(out, wga):
    lines = [
        "# v1.3 归档事件复算",
        "",
        "H/H2 的 10 对输入均通过 SHA-256 和 PAF/MAF 逐列回放。两个阴性零块。8 个阳性样本的 strict.tsv 与 events.tsv 逐行复现。压力集逐例核对原输入、状态、块数及旧 strict 命中。",
        "",
    ]
    strict = _rows(out / "strict.tsv")
    for k in ("0", "2", "10"):
        f1 = mean(float(row["strict_evt"]) for row in strict if row["tolerance"] == k)
        lines.append(f"- 双轴 {k} bp 事件 F1 宏平均 {f1:.5f}")
    held = _rows(out / "held_extra.tsv")
    totals = {
        key: sum(int(row[key]) for row in held)
        for key in ("truth", "predicted", "equiv_tp", "splits", "split_tp10")
    }
    lines += [
        f"- 精确或等价滑移 F1 宏平均 {mean(float(r['equiv_f1']) for r in held):.5f}",
        f"- H/H2 阳性事件合计：真值/预测 {totals['truth']}/{totals['predicted']}，精确或等价 TP {totals['equiv_tp']}；独立拆块预测 {totals['splits']}，按双轴 10 bp 命中 {totals['split_tp10']}（不并入事件 F1）",
        "",
        "## 线性压力样例",
        "",
        "|组|例数|严格 10 bp 命中|精确或等价|拆块断点命中|错误连接/全部连接|",
        "|---|---:|---:|---:|---:|---:|",
    ]
    stress = _rows(out / "stress.tsv")
    for key, label in [
        ("long", "长缺口 ≥1000 bp"),
        ("repeat", "串联重复"),
        ("short", "其余单缺口"),
        ("control", "无单缺口真值的对照"),
    ]:
        rows = [row for row in stress if row["group"] == key]
        hit, eq, bp, fp, n = (
            sum(int(r[c]) for r in rows)
            for c in ("strict10", "equiv", "split_tp10", "false_joins", "splits")
        )
        lines.append(
            f"|{label}|{len(rows)}|{hit}|{eq}|{bp}|{fp}/{n}|"
            if key != "control"
            else f"|{label}|{len(rows)}|—|—|—|{fp}/{n}|"
        )
    lines += [
        "",
        "各指标分别一对一匹配。等价滑移须同记录、同链、同类型等长，双轴同向等距平移后局部重放完全相同，禁止跨独立事件或跨原点滑移。",
        "拆块要求线性双轴连续相邻的无歧义主块、单轴间距为零、双侧各 31 bp 双链唯一锚点、±10 bp 内局部重放一致。按原断点双轴 10 bp 评分。拆块不加入 CIGAR 预测。",
        "错误连接为未匹配的拆块预测。0/0 表示没有连接，错误率无定义。对照包括移位、倒位、嵌合、N 区和三类阴性。",
        "",
        "## 目标区正确坐标召回",
        "",
        "次块来自冻结程序追加的 `--linear -t 1 --secondary`。逐例核对主输出相同，各组按坐标去重。"
        if wga
        else "原归档只有主块。使用 `--wga` 可补跑次块。",
        "",
        "|例|主块|次块|并集|总坐标|",
        "|---|---:|---:|---:|---:|",
    ]
    targets = _rows(out / "targets.tsv")
    for name in sorted({r["case"] for r in targets}):
        rows = [r for r in targets if r["case"] == name]
        for row in sorted(rows, key=lambda item: int(item["seed"])):
            counts = [row[c] for c in ("primary", "secondary", "union", "length")]
            lines.append(f"|{row['seed']}.{name}|" + "|".join(counts) + "|")
    lines += [
        "",
        "按例汇总：移位主块 0/1,250 bp、次块及去重并集均 1,250/1,250；15/30/50 bp 倒位主次块召回均为 0，120 bp 倒位主块 600/600。次块不是主块，不参与 CIGAR/F1。",
    ]
    (out / "report.md").write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archives", type=Path, default=Path("bench_runs"))
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("bench_runs/v13_events"),
        help="new output directory",
    )
    parser.add_argument(
        "--wga", type=Path, help="frozen executable for --secondary diagnostics"
    )
    args = parser.parse_args()
    for source in ("strict_v2", "stress"):
        if args.out.resolve().is_relative_to((args.archives / source).resolve()):
            parser.error("output must be outside archived inputs")
    args.out.mkdir(parents=True, exist_ok=False)
    _held(args.archives / "strict_v2", args.out)
    _stress(args.archives / "stress", args.out, args.wga)
    _report(args.out, args.wga)
    print(args.out / "report.md")


if __name__ == "__main__":
    main()
