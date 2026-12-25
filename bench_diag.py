"""v1.4 diagnostics: A.4 historical replay & cold-start timing, B.4 regression attribution,
C.1 mismatch stratification (fixed vs auto, direct vs non-ref), and real-input star timing.
"""

import argparse
import csv
import itertools
import json
import math
import re
import statistics
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from Bio import Phylo

from bench_report import records, write
from bench_suite import ROOT, Run, digest, fasta, read
from bench_tree import _split_differences, distance, expected_alignment_strand, infer, matrices, representation
from wga_star import build_star, load_records, select_reference

ARCHIVE = ROOT / "bench_runs/v13_validation/blind16_resume_20261216/combined"
POSTHOC = ROOT / "bench_runs/v14_medoid_posthoc_20261218"
SUPPLEMENT = POSTHOC / "supplement"
REAL_DATA = ROOT / "bench_runs/data"

REGRESSION_TREES = ("s31001_h0.02", "s31008_h0.02", "s31005_h0.05", "s31008_h0.1")
TRANSFORM_CASE = ("s31005_h0.1", "sp00", "sp16", "sp17")


def _load_archive_index():
    verification = json.loads((ARCHIVE / "verification.json").read_text())
    tree_dirs = {
        row["tree"]: Path(row["directory"]) / row["tree"]
        for row in verification["methods_by_tree"]
    }
    commands, runs = {}, {}
    for folder in (ARCHIVE, SUPPLEMENT):
        for name, target in (("manifest", commands), ("runs", runs)):
            for row in records(folder / f"{name}.tsv"):
                target[row["id"]] = row
    choices = {row["tree"]: row for row in records(SUPPLEMENT / "choices.tsv")}
    return tree_dirs, commands, runs, choices


def _replay_archived_pair(tag, ref, qry, seqs, commands, runs, circular=True):
    spec = commands[tag]
    cmd = json.loads(spec["command"])
    msa_idx = cmd.index("--msa")
    msa = Path(cmd[msa_idx + 1])
    r, q = Path(cmd[-2]), Path(cmd[-1])
    paf = msa.with_suffix(".out")
    if json.loads(spec["inputs_sha256"]) != {str(p): digest(p) for p in (r, q)}:
        raise ValueError(f"{tag}: input digest mismatch")
    if runs[tag]["status"] not in ("ok", "no_hits") or runs[tag]["replayFail"] != "0":
        raise ValueError(f"{tag}: failed status or replay")
    parsed, proj = Run.validate_pair(paf, msa, r, q, tag, circular)
    return parsed, proj[ref], paf


def _build_star_maps(label, ref, seqs, sites, commands, runs, mode="raw", shifts=None):
    aligned_rows = {ref: seqs[ref]}
    homologs = {ref: sites[ref]}
    forward = {ref: np.ones(len(seqs[ref]), dtype=bool)}
    paf_texts = {}
    raw_q_coords = {ref: np.arange(len(seqs[ref]), dtype=np.int32)}
    for qry in sorted(seqs):
        if qry == ref:
            continue
        tag = f"{label}.{mode}.{ref}.{qry}"
        parsed, row, paf = _replay_archived_pair(tag, ref, qry, seqs, commands, runs, circular=True)
        aligned_rows[qry] = row
        paf_texts[qry] = paf.read_text()
        if mode == "raw":
            q_sites = sites[qry]
            sign = "+"
            q_len = len(seqs[qry])
            shift = 0
        else:
            _, q_sites = representation(seqs[qry], sites[qry], shifts[qry], mode)
            sign = expected_alignment_strand(mode, ref, qry, "sp00")
            q_len = len(seqs[qry])
            shift = shifts[qry]
        mapped = np.zeros(len(seqs[ref]), dtype=np.int64)
        orient = np.zeros(len(seqs[ref]), dtype=bool)
        qcoord = np.full(len(seqs[ref]), -1, dtype=np.int32)
        for _, _, x, strand, y in parsed["aligned"]:
            mapped[x] = q_sites[y]
            orient[x] = (strand == "+") if sign == "+" else (strand == "-")
            if mode == "raw":
                qcoord[x] = y
            else:
                y_unrc = (q_len - 1 - y) if mode in ("rc", "both") else y
                qcoord[x] = (y_unrc + shift) % q_len if mode in ("rot", "both") else y_unrc
        homologs[qry] = mapped
        forward[qry] = orient
        raw_q_coords[qry] = qcoord
    return aligned_rows, homologs, forward, raw_q_coords, paf_texts


def _pair_coordinate_diff(hom_a1, fwd_a1, hom_b1, fwd_b1, hom_a2, fwd_a2, hom_b2, fwd_b2):
    """Compare induced (site_a -> site_b, rel_strand) mappings between two stars or modes.

    Works even when the two stars use different reference coordinate axes by indexing
    on the mapped truth site ID of leaf a (and counting collisions if any).
    """
    def extract(ha, fa, hb, fb):
        mask = (ha != 0) & (hb != 0)
        mapping = {}
        for sa, sb, same in zip(ha[mask], hb[mask], fa[mask] == fb[mask]):
            mapping[int(sa)] = (int(sb), bool(same))
        return mapping

    m1 = extract(hom_a1, fwd_a1, hom_b1, fwd_b1)
    m2 = extract(hom_a2, fwd_a2, hom_b2, fwd_b2)
    keys1, keys2 = set(m1), set(m2)
    added = len(keys2 - keys1)
    lost = len(keys1 - keys2)
    added_tp = sum(1 for k in (keys2 - keys1) if m2[k][0] == k and m2[k][1])
    lost_tp = sum(1 for k in (keys1 - keys2) if m1[k][0] == k and m1[k][1])
    replaced = 0
    strand_changed = 0
    for k in keys1 & keys2:
        b1, s1 = m1[k]
        b2, s2 = m2[k]
        if b1 == b2 and s1 != s2:
            strand_changed += 1
        elif b1 != b2:
            replaced += 1
            if s1 != s2:
                strand_changed += 1
    return {
        "added": added,
        "added_tp": added_tp,
        "added_fp": added - added_tp,
        "lost": lost,
        "lost_tp": lost_tp,
        "lost_fp": lost - lost_tp,
        "replaced": replaced,
        "strand_changed": strand_changed,
    }


def detect_regressions(per_tree_rows, transform_rows=None, mae_tol=0.0):
    """Detect MAE regressions, split regressions, and transform JC jumps from summary rows."""
    findings = []
    by_tree = defaultdict(dict)
    for row in per_tree_rows:
        by_tree[row["tree"]][row["strategy"]] = row
    for tree, strats in sorted(by_tree.items()):
        if "fixed" not in strats or "auto15" not in strats:
            continue
        f_mae = float(strats["fixed"]["mae_W_T"])
        a_mae = float(strats["auto15"]["mae_W_T"])
        if a_mae - f_mae > mae_tol:
            findings.append(
                {
                    "tree": tree,
                    "kind": "mae_regression",
                    "fixed": f_mae,
                    "auto": a_mae,
                    "delta": a_mae - f_mae,
                }
            )
        f_splits = int(strats["fixed"]["splits"])
        a_splits = int(strats["auto15"]["splits"])
        if a_splits > f_splits:
            findings.append(
                {
                    "tree": tree,
                    "kind": "split_regression",
                    "fixed": f_splits,
                    "auto": a_splits,
                    "delta": a_splits - f_splits,
                }
            )
    for row in transform_rows or []:
        delta = abs(float(row["jc_transform"]) - float(row["jc_raw"]))
        if delta > 1e-4:
            findings.append(
                {
                    "tree": row["tree"],
                    "kind": f"transform_jc_shift_{row['mode']}",
                    "fixed": float(row["jc_raw"]),
                    "auto": float(row["jc_transform"]),
                    "delta": delta,
                }
            )
    return findings


def run_attribution(out):
    """B.4: per-coordinate attribution for the 5 historical regression cases."""
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    tree_dirs, commands, runs, choices = _load_archive_index()

    summary_rows = []
    pair_detail_rows = []
    split_rows = []

    for label in REGRESSION_TREES:
        folder = tree_dirs[label]
        seqs = read(folder / "raw.fa")
        names = sorted(seqs)
        with np.load(folder / "sites.npz") as archive:
            sites = {name: archive[name] for name in names}
        truth_tree = Phylo.read(folder / "truth.nwk", "newick")
        auto_ref = choices[label]["ref"]

        # Truth JC distances
        ids = np.unique(np.concatenate(list(sites.values())))
        truth_msa = {}
        for name in names:
            row = np.full(len(ids), b"-", dtype="S1")
            row[np.searchsorted(ids, sites[name])] = np.frombuffer(seqs[name].encode(), dtype="S1")
            truth_msa[name] = row.tobytes().decode()
        t_dm = matrices(truth_msa)

        f_msa, f_hom, f_fwd, _, _ = _build_star_maps(label, "sp00", seqs, sites, commands, runs)
        a_msa, a_hom, a_fwd, _, _ = _build_star_maps(label, auto_ref, seqs, sites, commands, runs)
        f_dm, a_dm = matrices(f_msa), matrices(a_msa)

        f_nj, a_nj = infer(names, f_dm), infer(names, a_dm)
        f_miss, f_extra = _split_differences(truth_tree, f_nj)
        a_miss, a_extra = _split_differences(truth_tree, a_nj)

        totals = Counter()
        err_deltas = []
        for a, b in itertools.combinations(names, 2):
            diff = _pair_coordinate_diff(
                f_hom[a], f_fwd[a], f_hom[b], f_fwd[b],
                a_hom[a], a_fwd[a], a_hom[b], a_fwd[b],
            )
            t_jc, f_jc, a_jc = t_dm[a, b][2], f_dm[a, b][2], a_dm[a, b][2]
            d_jc = a_jc - f_jc
            d_abs = abs(a_jc - t_jc) - abs(f_jc - t_jc)
            err_deltas.append((d_abs, a, b, t_jc, f_jc, a_jc, d_jc, diff))
            for k, v in diff.items():
                totals[k] += v

        err_deltas.sort(key=lambda x: -x[0])
        for d_abs, a, b, t_jc, f_jc, a_jc, d_jc, diff in err_deltas[:15]:
            pair_detail_rows.append([
                label, "sp00", auto_ref, a, b, t_jc, f_jc, a_jc, d_jc, d_abs,
                diff["added"], diff["added_tp"], diff["added_fp"],
                diff["lost"], diff["lost_tp"], diff["lost_fp"],
                diff["replaced"], diff["strand_changed"],
            ])

        f_mae = statistics.mean(abs(f_dm[p][2] - t_dm[p][2]) for p in t_dm)
        a_mae = statistics.mean(abs(a_dm[p][2] - t_dm[p][2]) for p in t_dm)
        summary_rows.append([
            label, "fixed_vs_auto", "sp00", auto_ref, f_mae, a_mae, a_mae - f_mae,
            len(f_miss), len(a_miss),
            totals["added"], totals["added_tp"], totals["added_fp"],
            totals["lost"], totals["lost_tp"], totals["lost_fp"],
            totals["replaced"], totals["strand_changed"],
            f"{err_deltas[0][1]}/{err_deltas[0][2]}", err_deltas[0][0],
        ])
        if len(f_miss) != len(a_miss) or f_miss != a_miss:
            split_rows.append([
                label, "sp00", auto_ref, len(f_miss), len(a_miss),
                json.dumps(sorted(map(list, f_miss))),
                json.dumps(sorted(map(list, f_extra))),
                json.dumps(sorted(map(list, a_miss))),
                json.dumps(sorted(map(list, a_extra))),
                json.dumps(sorted(map(list, a_miss - f_miss))),
                json.dumps(sorted(map(list, a_extra - f_extra))),
            ])

    # Case 5: s31005_h0.1 sp16/sp17 transform strand difference
    t_label, t_ref, leaf_a, leaf_b = TRANSFORM_CASE
    folder = tree_dirs[t_label]
    seqs = read(folder / "raw.fa")
    with np.load(folder / "sites.npz") as archive:
        sites = {name: archive[name] for name in seqs}
    shifts_path = ARCHIVE / "shifts.tsv" if (ARCHIVE / "shifts.tsv").is_file() else folder.parent / "shifts.tsv"
    shifts = {
        row["leaf"]: int(row["shift"])
        for row in records(shifts_path)
        if row["tree"] == t_label
    }
    # Truth JC for (sp16, sp17)
    _, ia, ib = np.intersect1d(sites[leaf_a], sites[leaf_b], assume_unique=True, return_indices=True)
    sa = np.frombuffer(seqs[leaf_a].encode(), dtype="S1")[ia]
    sb = np.frombuffer(seqs[leaf_b].encode(), dtype="S1")[ib]
    p_truth = float(np.mean(sa != sb))
    t_jc_pair = -0.75 * math.log1p(-4 * p_truth / 3)

    mode_maps = {}
    for mode in ("raw", "rot", "rc", "both"):
        # Only need sp00->sp16 and sp00->sp17 for the sp16/sp17 attribution.
        sub_seqs = {k: seqs[k] for k in (t_ref, leaf_a, leaf_b)}
        sub_sites = {k: sites[k] for k in (t_ref, leaf_a, leaf_b)}
        msa_m, hom_m, fwd_m, qcoord_m, _ = _build_star_maps(
            t_label, t_ref, sub_seqs, sub_sites, commands, runs, mode=mode, shifts=shifts
        )
        mode_maps[mode] = (msa_m, hom_m, fwd_m, qcoord_m)

    raw_msa, raw_hom, raw_fwd, raw_qc = mode_maps["raw"]
    raw_jc_ab = distance(raw_msa[leaf_a], raw_msa[leaf_b])[2]
    transform_rows = []
    for mode in ("rot", "rc", "both"):
        m_msa, m_hom, m_fwd, m_qc = mode_maps[mode]
        m_jc_ab = distance(m_msa[leaf_a], m_msa[leaf_b])[2]
        # Direct coordinate diffs on sp00 axis for sp00->sp16, sp00->sp17, and induced sp16/sp17.
        per_leaf = {}
        for leaf in (leaf_a, leaf_b):
            r_c, t_c = raw_qc[leaf], m_qc[leaf]
            r_f, t_f = raw_fwd[leaf], m_fwd[leaf]
            r_present, t_present = r_c >= 0, t_c >= 0
            both_p = r_present & t_present
            per_leaf[leaf] = {
                "added": int((~r_present & t_present).sum()),
                "lost": int((r_present & ~t_present).sum()),
                "replaced": int((both_p & (r_c != t_c)).sum()),
                "strand_changed": int((both_p & (r_f != t_f)).sum()),
            }
        # Induced pair sp16/sp17 on the identical sp00 coordinate axis!
        r_pair = (raw_hom[leaf_a] != 0) & (raw_hom[leaf_b] != 0)
        m_pair = (m_hom[leaf_a] != 0) & (m_hom[leaf_b] != 0)
        both_pair = r_pair & m_pair
        added_ab = int((~r_pair & m_pair).sum())
        lost_ab = int((r_pair & ~m_pair).sum())
        replaced_ab = int(
            (both_pair & ((raw_hom[leaf_a] != m_hom[leaf_a]) | (raw_hom[leaf_b] != m_hom[leaf_b]))).sum()
        )
        strand_ab = int(
            (both_pair & ((raw_fwd[leaf_a] == raw_fwd[leaf_b]) != (m_fwd[leaf_a] == m_fwd[leaf_b]))).sum()
        )
        # Count base mismatches introduced on columns that changed
        ra_b = np.frombuffer(raw_msa[leaf_a].encode(), dtype="S1")
        rb_b = np.frombuffer(raw_msa[leaf_b].encode(), dtype="S1")
        ma_b = np.frombuffer(m_msa[leaf_a].encode(), dtype="S1")
        mb_b = np.frombuffer(m_msa[leaf_b].encode(), dtype="S1")
        raw_mm = int((r_pair & (ra_b != rb_b)).sum())
        mod_mm = int((m_pair & (ma_b != mb_b)).sum())
        transform_rows.append([
            t_label, t_ref, f"{leaf_a}/{leaf_b}", mode,
            t_jc_pair, raw_jc_ab, m_jc_ab, m_jc_ab - raw_jc_ab,
            int(r_pair.sum()), int(m_pair.sum()), raw_mm, mod_mm,
            added_ab, lost_ab, replaced_ab, strand_ab,
            json.dumps(per_leaf),
        ])

    write(
        out / "regression_summary.tsv",
        "tree kind fixed_ref auto_ref fixed_mae auto_mae mae_delta fixed_splits auto_splits "
        "added added_tp added_fp lost lost_tp lost_fp replaced strand_changed worst_pair worst_pair_err_delta",
        summary_rows,
    )
    write(
        out / "regression_top_pairs.tsv",
        "tree fixed_ref auto_ref a b truth_jc fixed_jc auto_jc jc_delta abs_err_delta "
        "added added_tp added_fp lost lost_tp lost_fp replaced strand_changed",
        pair_detail_rows,
    )
    write(
        out / "regression_splits.tsv",
        "tree fixed_ref auto_ref fixed_splits auto_splits fixed_missing fixed_extra "
        "auto_missing auto_extra new_missing new_extra",
        split_rows,
    )
    write(
        out / "transform_attribution.tsv",
        "tree ref pair mode truth_jc jc_raw jc_transform jc_delta raw_cols transform_cols "
        "raw_mismatches transform_mismatches added lost replaced strand_changed per_leaf_detail",
        transform_rows,
    )
    return summary_rows, split_rows, transform_rows


def _indel_boundary_distances(paf_text, ref_len):
    """For each ref column x in [0, ref_len), return distance to nearest I/D boundary."""
    boundaries = np.zeros(ref_len, dtype=bool)
    for line in paf_text.splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        tags = {t[:5]: t[5:] for t in fields[12:]}
        if tags.get("tp:A:", "P") != "P":
            continue
        r = int(fields[7])
        for num, op in re.findall(r"(\d+)([=XIDM])", tags["cg:Z:"]):
            n = int(num)
            if op in ("=", "X", "M"):
                r += n
            elif op == "I":
                if 0 <= r - 1 < ref_len:
                    boundaries[r - 1] = True
                if 0 <= r < ref_len:
                    boundaries[r] = True
            elif op == "D":
                if 0 <= r - 1 < ref_len:
                    boundaries[r - 1] = True
                if 0 <= r + n < ref_len:
                    boundaries[r + n] = True
                r += n
    pos = np.flatnonzero(boundaries)
    if not len(pos):
        return np.full(ref_len, 10**9, dtype=np.int32)
    idx = np.searchsorted(pos, np.arange(ref_len))
    dist = np.full(ref_len, 10**9, dtype=np.int32)
    right_ok = idx < len(pos)
    dist[right_ok] = np.minimum(dist[right_ok], pos[idx[right_ok]] - np.arange(ref_len)[right_ok])
    left_ok = idx > 0
    dist[left_ok] = np.minimum(dist[left_ok], np.arange(ref_len)[left_ok] - pos[idx[left_ok] - 1])
    return dist


def _load_history_site_sets(history_path):
    poly_ids, ssr_ids = set(), set()
    if not history_path.is_file():
        return poly_ids, ssr_ids
    for row in records(history_path):
        kind = row["type"]
        if kind not in ("poly", "SSR"):
            continue
        target = poly_ids if kind == "poly" else ssr_ids
        for token in row["site_ids"].split(","):
            if token:
                val = int(token)
                target.add(val)
                target.add(-val)
    return poly_ids, ssr_ids


def run_stratification(out, heights=None):
    """C.1: stratify fixed vs auto historical mismatches by indel distance and genomic features."""
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    tree_dirs, commands, runs, choices = _load_archive_index()
    per_tree_rows = []
    agg = defaultdict(lambda: [0, 0])  # (height, strategy, pair_group, category) -> [err, denom]

    for label, folder in sorted(tree_dirs.items()):
        h = label.rsplit("_h", 1)[-1]
        if heights and h not in heights:
            continue
        seqs = read(folder / "raw.fa")
        names = sorted(seqs)
        with np.load(folder / "sites.npz") as archive:
            sites = {name: archive[name] for name in names}
            labels = archive["labels"]
        poly_set, ssr_set = _load_history_site_sets(folder / "history.tsv")
        auto_ref = choices[label]["ref"]

        # Precompute truth homologous pair counts per pair for uncovered denominator.
        truth_shared = {
            (a, b): int(np.intersect1d(sites[a], sites[b], assume_unique=True).size)
            for a, b in itertools.combinations(names, 2)
        }

        for strategy, ref in (("fixed", "sp00"), ("auto15", auto_ref)):
            ref_len = len(seqs[ref])
            _, hom, fwd, _, pafs = _build_star_maps(label, ref, seqs, sites, commands, runs)
            indel_dist = {ref: np.full(ref_len, 10**9, dtype=np.int32)}
            for qry in names:
                if qry != ref:
                    indel_dist[qry] = _indel_boundary_distances(pafs[qry], ref_len)

            ref_sites = sites[ref]
            is_ir = labels[np.abs(ref_sites) - 1] == 1
            is_poly = np.isin(ref_sites, list(poly_set)) if poly_set else np.zeros(ref_len, dtype=bool)
            is_ssr = np.isin(ref_sites, list(ssr_set)) if ssr_set else np.zeros(ref_len, dtype=bool)

            counts = defaultdict(lambda: [0, 0])
            for a, b in itertools.combinations(names, 2):
                group = "direct" if ref in (a, b) else "nonref"
                ha, hb = hom[a], hom[b]
                fa, fb = fwd[a], fwd[b]
                both = (ha != 0) & (hb != 0)
                wrong_site = both & (ha != hb)
                wrong_strand = both & (ha == hb) & (fa != fb)
                wrong_any = wrong_site | wrong_strand
                tp_count = int((both & ~wrong_any).sum())
                dmin = np.minimum(indel_dist[a], indel_dist[b])

                bins = (
                    ("indel_d0", both & (dmin == 0)),
                    ("indel_d1_3", both & (dmin >= 1) & (dmin <= 3)),
                    ("indel_d4_10", both & (dmin >= 4) & (dmin <= 10)),
                    ("indel_dgt10", both & (dmin > 10)),
                    ("homopolymer", both & is_poly),
                    ("tandem_repeat", both & is_ssr),
                    ("IR", both & is_ir),
                    ("all_valid", both),
                )
                for cat, mask in bins:
                    denom = int(mask.sum())
                    errs = int((mask & wrong_any).sum())
                    counts[group, cat][0] += errs
                    counts[group, cat][1] += denom

                # Non-overlapping diagnostic categories with explicit denominators
                one_gap = (ha != 0) ^ (hb != 0)
                counts[group, "gap_one_sided"][0] += int(one_gap.sum())
                counts[group, "gap_one_sided"][1] += ref_len
                counts[group, "wrong_strand"][0] += int(wrong_strand.sum())
                counts[group, "wrong_strand"][1] += int(both.sum())
                t_n = truth_shared[a, b]
                counts[group, "uncovered_truth"][0] += max(0, t_n - tp_count)
                counts[group, "uncovered_truth"][1] += t_n

            for (group, cat), (err, denom) in sorted(counts.items()):
                rate = err / denom if denom else None
                per_tree_rows.append([label, h, strategy, ref, group, cat, err, denom, rate])
                agg[h, strategy, group, cat][0] += err
                agg[h, strategy, group, cat][1] += denom

    summary_rows = []
    for (h, strategy, group, cat), (err, denom) in sorted(agg.items()):
        summary_rows.append([h, strategy, group, cat, err, denom, err / denom if denom else None])

    write(
        out / "per_tree_stratification.tsv",
        "tree height strategy ref pair_group category error_or_count denominator rate",
        per_tree_rows,
    )
    write(
        out / "stratification_summary.tsv",
        "height strategy pair_group category error_or_count denominator rate",
        summary_rows,
    )
    return per_tree_rows, summary_rows


def run_history_replay(out, cold_start_runs=3):
    """A.4: verify 30 medoids, full CIGAR replay of 570 auto directions, cold-start time/RSS."""
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    tree_dirs, commands, runs, choices = _load_archive_index()

    choice_rows = []
    dir_rows = []
    cold_rows = []
    replayed_count = 0

    for label, folder in sorted(tree_dirs.items()):
        raw = folder / "raw.fa"
        expected = choices[label]
        expected_scores = json.loads(expected["scores"])
        recs = load_records(raw)
        sel = select_reference(recs, reference="auto", circular=True)
        if sel.reference != expected["ref"]:
            raise ValueError(f"{label}: medoid mismatch {sel.reference} != {expected['ref']}")
        max_diff = max(abs(sel.scores[k] - expected_scores[k]) for k in expected_scores)
        if max_diff > 1e-12:
            raise ValueError(f"{label}: score mismatch max_diff={max_diff}")
        choice_rows.append([
            label, sel.reference, expected["ref"], max_diff, sel.elapsed_seconds,
            expected["raw_sha256"], digest(raw), "ok",
        ])

        ref = sel.reference
        for qry in sorted(recs):
            if qry == ref:
                continue
            tag = f"{label}.raw.{ref}.{qry}"
            parsed, proj, _ = _replay_archived_pair(tag, ref, qry, recs, commands, runs, circular=True)
            replayed_count += 1
            dir_rows.append([
                label, ref, qry, tag, runs[tag]["status"], parsed["n_prim"],
                len(parsed["aligned"]), len(proj), "ok",
            ])

    # Cold-start subprocess timing + peak RSS on 3 representative full-length 20-leaf trees (0.02/0.05/0.1)
    sample_trees = [t for t in ("s31001_h0.02", "s31001_h0.05", "s31001_h0.1") if t in tree_dirs]
    for label in sample_trees:
        raw = tree_dirs[label] / "raw.fa"
        for rep in range(1, cold_start_runs + 1):
            with tempfile.NamedTemporaryFile(delete=False) as tf:
                tfile = Path(tf.name)
            try:
                cmd = [
                    "/usr/bin/time", "-f", "%e %U %S %M", "-o", str(tfile),
                    sys.executable, "-B", "-c",
                    f"from pathlib import Path; from wga_star import load_records, select_reference; "
                    f"sel = select_reference(load_records(Path({str(raw)!r}))); "
                    f"print(sel.reference, f'{{sel.elapsed_seconds:.6f}}')",
                ]
                proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=True)
                wall, usr, sys_t, rss = tfile.read_text().strip().split()
                ref_out, inner_s = proc.stdout.strip().split()
                cold_rows.append([label, rep, ref_out, float(wall), float(inner_s), float(usr) + float(sys_t), int(rss)])
            finally:
                tfile.unlink(missing_ok=True)

    write(
        out / "history_choices.tsv",
        "tree observed_ref expected_ref max_score_diff elapsed_s expected_sha observed_sha status",
        choice_rows,
    )
    write(
        out / "history_directions_replay.tsv",
        "tree ref qry tag status blocks aligned_bp proj_len status_check",
        dir_rows,
    )
    write(
        out / "cold_start_selection.tsv",
        "tree rep ref wall_s select_s cpu_s maxrss_kib",
        cold_rows,
    )
    return len(choice_rows), replayed_count, cold_rows


def run_real_star_timing(wga, out, repeats=5, threads=4, sim_fasta=None):
    """Interleaved end-to-end timing of wga_star.py (auto vs explicit fixed) on 7 real plastomes."""
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    wga = Path(wga).resolve()

    # Build the 7-record real plastome multi-FASTA.
    real_recs = {}
    for fa in sorted(REAL_DATA.glob("NC_*.fa")):
        real_recs.update(read(fa))
    if len(real_recs) < 2:
        raise FileNotFoundError(f"need >=2 real FASTAs in {REAL_DATA}")
    real_fa = out / "real7.fa"
    fasta(real_fa, real_recs)

    datasets = [("real7", real_fa, sorted(real_recs)[0])]
    if sim_fasta is not None:
        sim_path = Path(sim_fasta).resolve()
        sim_recs = read(sim_path)
        datasets.append(("sim20", sim_path, sorted(sim_recs)[0]))

    run_rows = []
    summary_rows = []

    def invoke_star(dataset_name, fa_path, ref_arg, phase, rep):
        run_dir = out / f"run_{dataset_name}_{ref_arg}_{phase}_r{rep}"
        time_file = out / f"time_{dataset_name}_{ref_arg}_{phase}_r{rep}.txt"
        cmd = [
            "/usr/bin/time", "-f", "%e %U %S %M", "-o", str(time_file),
            sys.executable, "-B", str(ROOT / "wga_star.py"),
            "--input", str(fa_path),
            "--reference", ref_arg,
            "--circular",
            "--wga", str(wga),
            "--threads", str(threads),
            "--out", str(run_dir),
        ]
        t0 = time.perf_counter()
        proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=True)
        wall = time.perf_counter() - t0
        _, usr, sys_t, rss = time_file.read_text().strip().split()
        star_sha = digest(run_dir / "star.fa")
        chosen = next(
            r["id"] for r in records(run_dir / "choices.tsv") if r["selected"] == "1"
        )
        sel_s = next(
            float(r["selection_seconds"]) for r in records(run_dir / "choices.tsv") if r["selected"] == "1"
        )
        projs = list(records(run_dir / "projections.tsv"))
        ok_q = sum(r["status"] in ("ok", "no_hits") for r in projs)
        row = {
            "dataset": dataset_name,
            "mode": "auto" if ref_arg == "auto" else "fixed",
            "ref_arg": ref_arg,
            "chosen_ref": chosen,
            "phase": phase,
            "rep": rep,
            "wall_s": wall,
            "select_s": sel_s,
            "cpu_s": float(usr) + float(sys_t),
            "maxrss_kib": int(rss),
            "queries_ok": ok_q,
            "queries_total": len(projs),
            "star_sha256": star_sha,
        }
        run_rows.append(row)
        return row

    for dataset_name, fa_path, fixed_id in datasets:
        # 1 warmup each
        invoke_star(dataset_name, fa_path, fixed_id, "warmup", 0)
        invoke_star(dataset_name, fa_path, "auto", "warmup", 0)
        # Interleaved repeats
        for rep in range(1, repeats + 1):
            order = (fixed_id, "auto") if rep % 2 else ("auto", fixed_id)
            for ref_arg in order:
                invoke_star(dataset_name, fa_path, ref_arg, "measure", rep)

        meas = [r for r in run_rows if r["dataset"] == dataset_name and r["phase"] == "measure"]
        f_rows = [r for r in meas if r["mode"] == "fixed"]
        a_rows = [r for r in meas if r["mode"] == "auto"]
        f_wall = statistics.median(r["wall_s"] for r in f_rows)
        a_wall = statistics.median(r["wall_s"] for r in a_rows)
        f_rss = statistics.median(r["maxrss_kib"] for r in f_rows)
        a_rss = statistics.median(r["maxrss_kib"] for r in a_rows)
        a_sel = statistics.median(r["select_s"] for r in a_rows)
        # Check deterministic star.fa across all repeats of each mode
        if len({r["star_sha256"] for r in f_rows}) != 1 or len({r["star_sha256"] for r in a_rows}) != 1:
            raise ValueError(f"{dataset_name}: non-deterministic star.fa across repeats")
        summary_rows.append([
            dataset_name, fixed_id, a_rows[0]["chosen_ref"], repeats,
            f_wall, a_wall, (a_wall - f_wall) / f_wall, a_sel,
            f_rss, a_rss, (a_rss - f_rss) / f_rss,
            f_rows[0]["star_sha256"], a_rows[0]["star_sha256"],
        ])

    fields = (
        "dataset mode ref_arg chosen_ref phase rep wall_s select_s cpu_s maxrss_kib "
        "queries_ok queries_total star_sha256"
    )
    write(out / "star_timing_runs.tsv", fields, ([r[k] for k in fields.split()] for r in run_rows))
    write(
        out / "star_timing_summary.tsv",
        "dataset fixed_ref auto_ref repeats fixed_median_wall_s auto_median_wall_s "
        "wall_rel_diff auto_median_select_s fixed_median_rss_kib auto_median_rss_kib "
        "rss_rel_diff fixed_star_sha256 auto_star_sha256",
        summary_rows,
    )
    return summary_rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    p_attr = sub.add_parser("attribution", help="B.4 historical regression attribution")
    p_attr.add_argument("--out", type=Path, required=True)
    p_strat = sub.add_parser("stratify", help="C.1 fixed vs auto mismatch stratification")
    p_strat.add_argument("--out", type=Path, required=True)
    p_strat.add_argument("--heights", nargs="+", default=None)
    p_hist = sub.add_parser("replay-history", help="A.4 30 medoids, 570 CIGAR replays, cold-start timing")
    p_hist.add_argument("--out", type=Path, required=True)
    p_hist.add_argument("--cold-runs", type=int, default=3)
    p_real = sub.add_parser("real-star-timing", help="Interleaved wga_star timing on 7 real plastomes")
    p_real.add_argument("--wga", type=Path, default=ROOT / "bench_runs/v13/wga3_final")
    p_real.add_argument("--out", type=Path, required=True)
    p_real.add_argument("--repeats", type=int, default=5)
    p_real.add_argument("--threads", type=int, default=4)
    p_real.add_argument("--sim-fasta", type=Path, default=None)
    args = parser.parse_args(argv)
    if args.command == "attribution":
        s, sp, tr = run_attribution(args.out)
        print(f"Attribution complete: {len(s)} tree cases, {len(sp)} split changes, {len(tr)} transforms -> {args.out}")
    elif args.command == "stratify":
        pt, sm = run_stratification(args.out, heights=args.heights)
        print(f"Stratification complete: {len(pt)} per-tree rows, {len(sm)} summary rows -> {args.out}")
    elif args.command == "replay-history":
        c, d, cold = run_history_replay(args.out, cold_start_runs=args.cold_runs)
        print(f"Historical replay complete: {c} choices, {d} full CIGAR replays, {len(cold)} cold-start timings -> {args.out}")
    elif args.command == "real-star-timing":
        rows = run_real_star_timing(args.wga, args.out, args.repeats, args.threads, args.sim_fasta)
        print(f"Real star timing complete: {len(rows)} dataset(s) -> {args.out}")


if __name__ == "__main__":
    main()
