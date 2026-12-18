#!/usr/bin/env python3
"""v1.1 细胞器基因组比对分离式基准评测、Indel 事件级验证、跨尺度零假设核查与传统注释分区基线实跑对照脚本。

特点：
  1. 严格三集分离：
     - 调参集 Family T（seed 1001..1006，含 1-2 bp 微 indel、中/高分化叶绿体、80% AT 线粒体、孤立 75 bp tRNA、70%/75%/85% AT 阴性对照）；
     - 冻结留出集 Family H（seed 9001..9007，与 v1 审查完全同种子，用于前/后严格对照）；
     - 全新未见留出集 Family H2（seed 9501..9505，含 1-2 bp 短 indel、邻近异号 indel 对及 85% AT 阴性对照）；
  2. 三层正交真值核验：
     - 碱基对 F1：(ref_pos, strand, qry_fwd_pos) 精确匹配；
     - 列级 Gap 准确率：PAF & MAF 逐列核查 I/D 落在真值插入/缺失 vs 同源碱基 (fpHom)，并给出全列联合 FullCol_F1；
     - 事件级 Indel 准确率：按位置与长度匹配每个真实 indel 事件，汇报 Evt_Prec / Evt_Rec / Evt_F1、定位误差（中位/p95）与分长度召回 (1-2bp / 3-50bp / >=100bp)；
  3. 强制核查每次子进程退出码 (rc==0)、必选日志字段 ([calib]/[cand]/[ext] replayFail==0/[out]) 与状态 (ok / no_hits)；
  4. 孤立 75 bp tRNA 按精确 (rpos, '+', q_fwd_pos) 真值坐标同时报告元件级召回与碱基级定位精度；
  5. 跨长度 (5k/16k/50k/153k) × 跨 AT (50%/70%/82%) rev(Ref) 校准矩阵评估与短元件召回；
  6. 在相同留出集上实际运行传统“注释→拆分 CDS/IGS→逐区 Gotoh 全局比对→拼接”基线（Oracle 同打分、Oracle 经典仿射、不完美注释）并做同口径对比。
"""

import argparse
import os
import random
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from collections import defaultdict

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
BASES = "ACGT"
CIGAR_RE = re.compile(r"(\d+)([=XIDM])")


def rc(s: str) -> str:
    return s.translate(COMP)[::-1]


def gen_seq(rng, n: int, at_frac: float) -> str:
    pA = at_frac * 0.5
    pC = (1.0 - at_frac) * 0.5
    out = []
    for _ in range(n):
        u = rng.random()
        if u < pA:
            out.append("A")
        elif u < 2.0 * pA:
            out.append("T")
        elif u < 2.0 * pA + pC:
            out.append("C")
        else:
            out.append("G")
    return "".join(out)


def evolve_segment(rng, seq: str, sub_rate: float, indel_events, at_frac: float):
    """演化一段序列并返回 (mutated_seq, pairs, ev_records)。
    pairs: [(ref_local_idx, qry_local_idx)] 表示精确同源碱基对。
    ev_records: [(kind 'I'|'D', r_local_anchor, q_local_anchor, length)]
    """
    ev_map = {}
    for pos, kind, length in indel_events:
        ev_map[pos] = (kind, length)
    out = []
    pairs = []
    ev_records = []
    i = 0
    n = len(seq)
    while i < n:
        if i in ev_map:
            kind, length = ev_map[i]
            if kind == "D":
                dlen = min(length, n - i)
                ev_records.append(("D", i, len(out), dlen))
                i += dlen
                continue
            elif kind == "I":
                ins = gen_seq(rng, length, at_frac)
                ev_records.append(("I", i, len(out), length))
                out.extend(ins)
        c = seq[i]
        if c in BASES and rng.random() < sub_rate:
            c2 = rng.choice([b for b in BASES if b != c])
        else:
            c2 = c
        q_idx = len(out)
        out.append(c2)
        pairs.append((i, q_idx))
        i += 1
    return "".join(out), pairs, ev_records


def build_plastome_case(seed: int, cds_sub: float, igs_sub: float, trna_sub: float,
                        inv_ssc: bool = True, rot: int = 0, full_rc: bool = False,
                        ir_expand: int = 0, big_indel: int = 150, short_indels: bool = False):
    """构建带精确碱基级真值与精确 indel 事件真值的 153 kb 叶绿体四分体对照。
    short_indels=False 时与 v1 留出集 Family H 保持 100% 逐碱基一致的随机序列！
    """
    rng = random.Random(seed)

    ref_parts = []
    qry_parts = []
    raw_truth = []      # (rpos, qpos_raw, strand_rel, kind)
    raw_events = []     # (kind 'I'|'D', r_anchor, q_anchor_raw, length, region)
    ann_regions = []    # (kind, r_start, r_end, q_start_raw, q_end_raw, strand_rel)

    r_off = 0
    q_off = 0

    # 1) LSC (~85 kb): 40x (1kb CDS + 1kb IGS) + 2x microInv + 10x tRNA + 2kb tail CDS
    for i in range(40):
        cds = gen_seq(rng, 1000, 0.60)
        indels = []
        if i % 5 == 2:
            indels.append((300, "I" if (i % 2 == 0) else "D", rng.choice([3, 6, 9])))
        if short_indels and i % 4 == 1:
            indels.append((650, "I" if (i % 8 == 1) else "D", 1 if (i % 3 == 0) else 2))
        indels.sort()
        q_cds, pairs, evs = evolve_segment(rng, cds, cds_sub, indels, 0.60)
        ref_parts.append(cds)
        qry_parts.append(q_cds)
        for rp, qp in pairs:
            raw_truth.append((r_off + rp, q_off + qp, "+", "CDS"))
        for k, ra, qa, ln in evs:
            raw_events.append((k, r_off + ra, q_off + qa, ln, "CDS"))
        ann_regions.append(("CDS", r_off, r_off + len(cds), q_off, q_off + len(q_cds), "+"))
        r_off += len(cds)
        q_off += len(q_cds)

        igs = gen_seq(rng, 1000, 0.75)
        indels = []
        if i == 10 and big_indel > 0:
            indels.append((450, "I", big_indel))
        elif i == 25 and big_indel > 0:
            indels.append((400, "D", min(big_indel, 200)))
        elif i % 3 == 0:
            indels.append((500, "I" if (i % 2 == 0) else "D", rng.choice([8, 15, 30, 50])))
        if short_indels:
            if i % 5 == 1:
                indels.append((220, "I", 1))
            elif i % 5 == 3:
                indels.append((220, "D", 2))
            elif i == 14:
                # 邻近异号 1-bp indel 对（相距 25 bp）验证高 O1 不会误杀真实相近微 indel
                indels.append((250, "I", 1))
                indels.append((275, "D", 1))
        indels.sort()
        q_igs, pairs, evs = evolve_segment(rng, igs, igs_sub, indels, 0.75)
        ref_parts.append(igs)
        qry_parts.append(q_igs)
        for rp, qp in pairs:
            raw_truth.append((r_off + rp, q_off + qp, "+", "IGS"))
        for k, ra, qa, ln in evs:
            raw_events.append((k, r_off + ra, q_off + qa, ln, "IGS"))
        ann_regions.append(("IGS", r_off, r_off + len(igs), q_off, q_off + len(q_igs), "+"))
        r_off += len(igs)
        q_off += len(q_igs)

    # 2x micro-inversions (120 bp each) surrounded by 400bp/480bp IGS
    for _ in range(2):
        for seg_len, kind, div, is_inv in [(400, "IGS", igs_sub, False),
                                           (120, "microInv", cds_sub, True),
                                           (480, "IGS", igs_sub, False)]:
            seg = gen_seq(rng, seg_len, 0.75 if kind == "IGS" else 0.58)
            q_seg, pairs, _ = evolve_segment(rng, seg, div, [], 0.75)
            if is_inv:
                q_seg_out = rc(q_seg)
                Lseg = len(q_seg_out)
                ref_parts.append(seg)
                qry_parts.append(q_seg_out)
                for rp, qp in pairs:
                    raw_truth.append((r_off + rp, q_off + (Lseg - 1 - qp), "-", "microInv"))
                ann_regions.append(("microInv", r_off, r_off + len(seg), q_off, q_off + Lseg, "-"))
                r_off += len(seg)
                q_off += Lseg
            else:
                ref_parts.append(seg)
                qry_parts.append(q_seg)
                for rp, qp in pairs:
                    raw_truth.append((r_off + rp, q_off + qp, "+", kind))
                ann_regions.append((kind, r_off, r_off + len(seg), q_off, q_off + len(q_seg), "+"))
                r_off += len(seg)
                q_off += len(q_seg)

    # 10x (25bp divergent IGS + 75bp tRNA) + 2000 bp tail CDS
    for _ in range(10):
        fl = gen_seq(rng, 25, 0.78)
        q_fl, pairs, _ = evolve_segment(rng, fl, min(0.45, igs_sub + 0.12), [], 0.78)
        ref_parts.append(fl); qry_parts.append(q_fl)
        for rp, qp in pairs:
            raw_truth.append((r_off + rp, q_off + qp, "+", "IGS"))
        ann_regions.append(("IGS", r_off, r_off + len(fl), q_off, q_off + len(q_fl), "+"))
        r_off += len(fl); q_off += len(q_fl)

        tr = gen_seq(rng, 75, 0.52)
        q_tr, pairs, _ = evolve_segment(rng, tr, trna_sub, [], 0.52)
        ref_parts.append(tr); qry_parts.append(q_tr)
        for rp, qp in pairs:
            raw_truth.append((r_off + rp, q_off + qp, "+", "tRNA"))
        ann_regions.append(("tRNA", r_off, r_off + len(tr), q_off, q_off + len(q_tr), "+"))
        r_off += len(tr); q_off += len(q_tr)

    tail_cds = gen_seq(rng, 2000, 0.58)
    q_tail, pairs, _ = evolve_segment(rng, tail_cds, cds_sub, [], 0.58)
    ref_parts.append(tail_cds); qry_parts.append(q_tail)
    for rp, qp in pairs:
        raw_truth.append((r_off + rp, q_off + qp, "+", "CDS"))
    ann_regions.append(("CDS", r_off, r_off + len(tail_cds), q_off, q_off + len(q_tail), "+"))
    r_off += len(tail_cds); q_off += len(q_tail)

    # 2) IRb (25 kb) + SSC (18 kb) + IRa (25 kb = rc(IRb))
    irb_ref = gen_seq(rng, 25000, 0.56)
    ssc_ref = gen_seq(rng, 18000, 0.72)
    ira_ref = rc(irb_ref)

    ir_div = max(0.03, cds_sub * 0.65)
    ssc_div = (cds_sub + igs_sub) * 0.5
    irb_q, irb_pairs, irb_evs = evolve_segment(rng, irb_ref, ir_div, [(12000, "I", 12)], 0.56)
    ssc_q_fwd, ssc_pairs, ssc_evs = evolve_segment(rng, ssc_ref, ssc_div, [(9000, "D", 18)], 0.72)

    if ir_expand > 0:
        exp_seq = ssc_q_fwd[:ir_expand]
        ssc_core = ssc_q_fwd[ir_expand:]
        irb_q_full = irb_q + exp_seq
        ira_q_full = rc(irb_q_full)
        ssc_q_out = rc(ssc_core) if inv_ssc else ssc_core
    else:
        irb_q_full = irb_q
        ira_q_full = rc(irb_q)
        ssc_q_out = rc(ssc_q_fwd) if inv_ssc else ssc_q_fwd

    # Record IRb
    ref_parts.append(irb_ref); qry_parts.append(irb_q_full)
    for rp, qp in irb_pairs:
        raw_truth.append((r_off + rp, q_off + qp, "+", "IRb"))
    for k, ra, qa, ln in irb_evs:
        raw_events.append((k, r_off + ra, q_off + qa, ln, "IRb"))
    ann_regions.append(("IRb", r_off, r_off + len(irb_ref), q_off, q_off + len(irb_q), "+"))
    r_off += len(irb_ref)
    q_off += len(irb_q_full)

    # Record SSC
    ref_parts.append(ssc_ref); qry_parts.append(ssc_q_out)
    Lssc_q = len(ssc_q_out)
    for rp, qp in ssc_pairs:
        if ir_expand > 0 and qp < ir_expand:
            continue
        qp_adj = qp - ir_expand
        if inv_ssc:
            raw_truth.append((r_off + rp, q_off + (Lssc_q - 1 - qp_adj), "-", "SSC"))
        else:
            raw_truth.append((r_off + rp, q_off + qp_adj, "+", "SSC"))
    for k, ra, qa, ln in ssc_evs:
        if ir_expand > 0 and qa < ir_expand:
            continue
        qa_adj = qa - ir_expand
        if inv_ssc:
            q_anchor = q_off + (Lssc_q - qa_adj - (ln if k == "I" else 0))
            raw_events.append((k, r_off + ra, q_anchor, ln, "SSC"))
        else:
            raw_events.append((k, r_off + ra, q_off + qa_adj, ln, "SSC"))
    ann_regions.append(("SSC", r_off, r_off + len(ssc_ref), q_off, q_off + Lssc_q, "-" if inv_ssc else "+"))
    r_off += len(ssc_ref)
    q_off += Lssc_q

    # Record IRa (mirrors IRb including its 12 bp insertion!)
    ref_parts.append(ira_ref); qry_parts.append(ira_q_full)
    Lirb_r = len(irb_ref)
    Lirb_q = len(irb_q)
    ira_q_offset = len(ira_q_full) - Lirb_q
    for rp, qp in irb_pairs:
        ira_rp = Lirb_r - 1 - rp
        ira_qp = ira_q_offset + (Lirb_q - 1 - qp)
        raw_truth.append((r_off + ira_rp, q_off + ira_qp, "+", "IRa"))
    for k, ra, qa, ln in irb_evs:
        # Mirror coordinates into IRa
        if k == "I":
            ira_ra = Lirb_r - ra
            ira_qa = ira_q_offset + (Lirb_q - qa - ln)
        else:
            ira_ra = Lirb_r - ra - ln
            ira_qa = ira_q_offset + (Lirb_q - qa)
        raw_events.append((k, r_off + ira_ra, q_off + ira_qa, ln, "IRa"))
    ann_regions.append(("IRa", r_off, r_off + len(ira_ref), q_off + ira_q_offset, q_off + len(ira_q_full), "+"))
    r_off += len(ira_ref)
    q_off += len(ira_q_full)

    ref_s = "".join(ref_parts)
    qry_raw = "".join(qry_parts)
    Lr, Lq = len(ref_s), len(qry_raw)

    rot = rot % Lq
    qry_rot = qry_raw[rot:] + qry_raw[:rot]
    qry_final = rc(qry_rot) if full_rc else qry_rot

    truth = {}
    for rp, qp_raw, st, kind in raw_truth:
        qp_r = (qp_raw - rot) % Lq
        if full_rc:
            qp_f = Lq - 1 - qp_r
            st_f = "-" if st == "+" else "+"
        else:
            qp_f = qp_r
            st_f = st
        truth[(rp, st_f)] = (qp_f, kind)

    # Transform indel events into final (r_anchor, q_fwd_anchor) coordinates
    events = []
    for k, ra, qa_raw, ln, reg in raw_events:
        if full_rc:
            # In raw rotated coords, insertion spans [qa_raw - rot, qa_raw - rot + ln) mod Lq
            if k == "I":
                q_end_r = (qa_raw + ln - 1 - rot) % Lq
                q_f = Lq - 1 - q_end_r
            else:
                q_r = (qa_raw - rot) % Lq
                q_f = (Lq - q_r) % Lq
        else:
            q_f = (qa_raw - rot) % Lq
        events.append({"kind": k, "r_pos": ra, "q_pos": q_f, "len": ln, "region": reg})

    # Transform annotation regions into final query forward coordinates (allowing qEnd > Lq for circular wrap)
    ann_final = []
    for kind, rs, re_, qs_raw, qe_raw, st in ann_regions:
        qlen_reg = qe_raw - qs_raw
        if qlen_reg <= 0:
            continue
        if full_rc:
            q_end_r = (qe_raw - 1 - rot) % Lq
            q_st_f = Lq - 1 - q_end_r
            st_f = "-" if st == "+" else "+"
        else:
            q_st_f = (qs_raw - rot) % Lq
            st_f = st
        ann_final.append((kind, rs, re_, q_st_f, q_st_f + qlen_reg, st_f))

    # Cross-check event totals against exact base-level truth maps (when ir_expand == 0)
    if ir_expand == 0:
        true_q_hom = {v[0] for v in truth.values()}
        true_r_hom = {k[0] for k in truth.keys()}
        assert sum(e["len"] for e in events if e["kind"] == "I") == Lq - len(true_q_hom), \
            f"I event sum mismatch: {sum(e['len'] for e in events if e['kind']=='I')} vs {Lq - len(true_q_hom)}"
        assert sum(e["len"] for e in events if e["kind"] == "D") == Lr - len(true_r_hom), \
            f"D event sum mismatch: {sum(e['len'] for e in events if e['kind']=='D')} vs {Lr - len(true_r_hom)}"

    return ref_s, qry_final, truth, ann_final, events


def build_mitogenome_case(seed: int, at_frac: float = 0.80, sub_rate: float = 0.20, short_indels: bool = False):
    """构建 16 kb 高 AT 动物线粒体（无 IR，含 1.5 kb 基因倒位与 indel）。"""
    rng = random.Random(seed)
    segs = [
        (5000, "CDS", sub_rate * 0.75,
         [(1200, "D", 6), (3400, "I", 9)] + ([(2200, "I", 1), (4100, "D", 2)] if short_indels else []), False),
        (1500, "rearr", sub_rate * 0.85, [(700, "I", 15)], True),
        (4500, "CDS", sub_rate * 0.85,
         [(2000, "D", 30)] + ([(900, "D", 1)] if short_indels else []), False),
        (5000, "IGS", sub_rate * 1.15,
         [(1500, "I", 36), (3500, "D", 12)] + ([(600, "I", 2), (2600, "D", 1)] if short_indels else []), False),
    ]
    ref_parts, qry_parts, raw_truth, raw_events = [], [], [], []
    r_off = q_off = 0
    for n, kind, div, indels, is_inv in segs:
        indels = sorted(indels)
        s = gen_seq(rng, n, at_frac)
        qs, pairs, evs = evolve_segment(rng, s, div, indels, at_frac)
        if is_inv:
            qs = rc(qs)
            Ls = len(qs)
            for rp, qp in pairs:
                raw_truth.append((r_off + rp, q_off + (Ls - 1 - qp), "-", kind))
            for k, ra, qa, ln in evs:
                qa_inv = Ls - qa - (ln if k == "I" else 0)
                raw_events.append((k, r_off + ra, q_off + qa_inv, ln, kind))
        else:
            for rp, qp in pairs:
                raw_truth.append((r_off + rp, q_off + qp, "+", kind))
            for k, ra, qa, ln in evs:
                raw_events.append((k, r_off + ra, q_off + qa, ln, kind))
        ref_parts.append(s); qry_parts.append(qs)
        r_off += len(s); q_off += len(qs)

    ref_s = "".join(ref_parts)
    qry_raw = "".join(qry_parts)
    Lq = len(qry_raw)
    rot = 4300 % Lq
    qry_s = qry_raw[rot:] + qry_raw[:rot]
    truth = {(rp, st): ((qp_raw - rot) % Lq, kind) for rp, qp_raw, st, kind in raw_truth}
    events = [{"kind": k, "r_pos": ra, "q_pos": (qa_raw - rot) % Lq, "len": ln, "region": reg}
              for k, ra, qa_raw, ln, reg in raw_events]
    return ref_s, qry_s, truth, events


def build_isolated_trna_case(seed: int, n_trna: int = 20, div: float = 0.20):
    """构建孤立 75 bp tRNA（夹在 500 bp 完全无关随机间隔中），测量直接播种真值召回与定位精度。"""
    rng = random.Random(seed)
    ref_parts, qry_parts = [], []
    truth = {}
    trna_ranges = []
    r_off = q_off = 0
    for _ in range(n_trna):
        sp_r = gen_seq(rng, 500, 0.72)
        sp_q = gen_seq(rng, 500, 0.72)
        ref_parts.append(sp_r); qry_parts.append(sp_q)
        r_off += 500; q_off += 500
        tr = gen_seq(rng, 75, 0.52)
        qtr, pairs, _ = evolve_segment(rng, tr, div, [], 0.52)
        ref_parts.append(tr); qry_parts.append(qtr)
        trna_ranges.append((r_off, r_off + 75))
        for rp, qp in pairs:
            truth[(r_off + rp, "+")] = (q_off + qp, "tRNA_iso")
        r_off += 75; q_off += 75
    ref_parts.append(gen_seq(rng, 500, 0.72))
    qry_parts.append(gen_seq(rng, 500, 0.72))
    return "".join(ref_parts), "".join(qry_parts), truth, trna_ranges


def build_short_calib_case(seed: int, length: int, at_frac: float, div: float = 0.20):
    """构建跨长度 × 跨 AT 校准评测用例（内嵌若干 75 bp tRNA 与 150 bp 短 CDS）。"""
    rng = random.Random(seed)
    ref_parts, qry_parts, raw_truth = [], [], []
    r_off = q_off = 0
    # 留出尾部插入 4 条 75 bp tRNA + 4 条 150 bp 短 CDS（总计 900 bp）
    n_elem = 4 if length >= 5000 else 2
    elem_bp = n_elem * (75 + 150)
    bg_bp = max(500, length - elem_bp)
    chunk_bg = bg_bp // (n_elem + 1)
    rem_bg = bg_bp - chunk_bg * (n_elem + 1)

    for idx in range(n_elem):
        bg = gen_seq(rng, chunk_bg, at_frac)
        qbg, pairs, _ = evolve_segment(rng, bg, div, [], at_frac)
        ref_parts.append(bg); qry_parts.append(qbg)
        for rp, qp in pairs:
            raw_truth.append((r_off + rp, q_off + qp, "+", "bg"))
        r_off += len(bg); q_off += len(qbg)

        tr = gen_seq(rng, 75, 0.52)
        qtr, pairs, _ = evolve_segment(rng, tr, div, [], 0.52)
        ref_parts.append(tr); qry_parts.append(qtr)
        for rp, qp in pairs:
            raw_truth.append((r_off + rp, q_off + qp, "+", "tRNA75"))
        r_off += len(tr); q_off += len(qtr)

        sc = gen_seq(rng, 150, 0.60)
        qsc, pairs, _ = evolve_segment(rng, sc, div, [], 0.60)
        ref_parts.append(sc); qry_parts.append(qsc)
        for rp, qp in pairs:
            raw_truth.append((r_off + rp, q_off + qp, "+", "sCDS150"))
        r_off += len(sc); q_off += len(qsc)

    tail = gen_seq(rng, chunk_bg + rem_bg, at_frac)
    qtail, pairs, _ = evolve_segment(rng, tail, div, [], at_frac)
    ref_parts.append(tail); qry_parts.append(qtail)
    for rp, qp in pairs:
        raw_truth.append((r_off + rp, q_off + qp, "+", "bg"))
    r_off += len(tail); q_off += len(qtail)

    ref_s = "".join(ref_parts)
    qry_raw = "".join(qry_parts)
    Lq = len(qry_raw)
    rot = (Lq // 3) % Lq
    qry_s = qry_raw[rot:] + qry_raw[:rot]
    truth = {(rp, st): ((qp_raw - rot) % Lq, kind) for rp, qp_raw, st, kind in raw_truth}
    return ref_s, qry_s, truth


def parse_paf_full(paf_text: str):
    """解析 PAF 主块全部对齐碱基对、逐列 I/D 坐标及预测 indel 事件列表。"""
    aligned = []      # (rname, qname, rpos, strand, q_fwd_pos)
    pred_I_bases = [] # q_fwd_pos of every CIGAR 'I' column
    pred_D_bases = [] # rpos of every CIGAR 'D' column
    pred_events = []  # {"kind": 'I'|'D', "r_pos": int, "q_pos": int, "len": int}
    n_prim = 0
    n_ambig = 0

    for line in paf_text.splitlines():
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 12:
            continue
        tags = {t[:5]: t[5:] for t in f[12:] if len(t) >= 5}
        if tags.get("tp:A:", "P") != "P":
            continue
        n_prim += 1
        if tags.get("am:i:") == "1" or f[11] == "0":
            n_ambig += 1
        cg = tags.get("cg:Z:", "")
        if not cg:
            continue
        qname, qlen, qs, qe, st = f[0], int(f[1]), int(f[2]), int(f[3]), f[4]
        rname, rs = f[5], int(f[7])
        r = rs
        q = (qlen - qe) if st == "-" else qs
        for m in CIGAR_RE.finditer(cg):
            ln = int(m.group(1))
            op = m.group(2)
            if op in ("=", "X", "M"):
                for _ in range(ln):
                    qf = (qlen - 1 - q) if st == "-" else q
                    aligned.append((rname, qname, r, st, qf))
                    r += 1
                    q += 1
            elif op == "D":
                qf_anc = (qlen - q) % qlen if st == "-" else (q % qlen)
                pred_events.append({"kind": "D", "r_pos": r, "q_pos": qf_anc, "len": ln})
                for _ in range(ln):
                    pred_D_bases.append(r)
                    r += 1
            elif op == "I":
                qf_start = (qlen - (q + ln)) if st == "-" else q
                pred_events.append({"kind": "I", "r_pos": r, "q_pos": qf_start, "len": ln})
                for _ in range(ln):
                    qf = (qlen - 1 - q) if st == "-" else q
                    pred_I_bases.append(qf)
                    q += 1

    return {
        "aligned": aligned,
        "I_bases": pred_I_bases,
        "D_bases": pred_D_bases,
        "events": pred_events,
        "n_prim": n_prim,
        "n_ambig": n_ambig,
    }


def verify_maf_gap_counts(maf_path: str, ref_name: str, qry_name: str):
    """直接读取实际输出的 .maf 文件，统计主块（按出现序列名）参考 gap 列 (query I) 与 query gap 列 (ref D)。"""
    maf_I = 0
    maf_D = 0
    blocks = 0
    with open(maf_path) as f:
        for line in f:
            if line.startswith("a "):
                blocks += 1
            elif line.startswith("s "):
                parts = line.split()
                if parts[1] == ref_name:
                    maf_I += parts[6].count("-")
                elif parts[1] == qry_name:
                    maf_D += parts[6].count("-")
    return blocks, maf_I, maf_D


def evaluate_alignment(parsed, truth, true_events, Lr: int, Lq: int, is_circular: bool = True, ir_expand: int = 0):
    """三层正交真值评测：碱基对 F1 + 列级 Gap 精度/全列 F1 + 事件级 Indel 精度/定位误差/分长度召回。"""
    aligned = parsed["aligned"]
    tot_pred_base = len(aligned)
    tp_base = 0
    kind_tp = defaultdict(int)
    kind_tot = defaultdict(int)
    true_q_hom = set()
    true_r_hom = set()
    for (rp, _), (qf, kind) in truth.items():
        kind_tot[kind] += 1
        true_r_hom.add(rp)
        true_q_hom.add(qf)

    seen_tp = set()
    for _, _, rpos, st, qf in aligned:
        val = truth.get((rpos, st))
        if val is not None and val[0] == qf:
            if (rpos, st) not in seen_tp:
                seen_tp.add((rpos, st))
                tp_base += 1
                kind_tp[val[1]] += 1

    tot_true_base = len(truth)
    base_prec = tp_base / tot_pred_base if tot_pred_base else 0.0
    base_rec = tp_base / tot_true_base if tot_true_base else 0.0
    base_f1 = (2 * base_prec * base_rec / (base_prec + base_rec)) if (base_prec + base_rec) else 0.0
    per_kind = {k: (kind_tp[k] / kind_tot[k] if kind_tot[k] else 0.0) for k in sorted(kind_tot)}

    # 列级 Gap 核查（I 落在真值插入 vs 真值同源 query 碱基；D 落在真值缺失 vs 真值同源 ref 碱基）
    true_I_set = set(range(Lq)) - true_q_hom
    true_D_set = set(range(Lr)) - true_r_hom
    if ir_expand > 0:
        # IR 扩张场景下用事件准确推导真值 I/D 集合，避免将扩张区混算为普通插入
        true_I_tot = sum(e["len"] for e in true_events if e["kind"] == "I")
        true_D_tot = sum(e["len"] for e in true_events if e["kind"] == "D")
    else:
        true_I_tot = len(true_I_set)
        true_D_tot = len(true_D_set)

    pred_I = parsed["I_bases"]
    pred_D = parsed["D_bases"]
    I_tp = sum(1 for qf in pred_I if qf not in true_q_hom)
    I_fpHom = sum(1 for qf in pred_I if qf in true_q_hom)
    D_tp = sum(1 for rp in pred_D if rp not in true_r_hom)
    D_fpHom = sum(1 for rp in pred_D if rp in true_r_hom)

    I_prec = I_tp / len(pred_I) if pred_I else (1.0 if true_I_tot == 0 else 0.0)
    I_rec = min(1.0, I_tp / true_I_tot) if true_I_tot else (1.0 if not pred_I else 0.0)
    D_prec = D_tp / len(pred_D) if pred_D else (1.0 if true_D_tot == 0 else 0.0)
    D_rec = min(1.0, D_tp / true_D_tot) if true_D_tot else (1.0 if not pred_D else 0.0)

    # 全列联合 F1（同时惩罚同源碱基被错写为 I/D 列及漏检真值 I/D）
    full_tp = tp_base + min(I_tp, true_I_tot) + min(D_tp, true_D_tot)
    full_pred = tot_pred_base + len(pred_I) + len(pred_D)
    full_true = tot_true_base + true_I_tot + true_D_tot
    full_prec = full_tp / full_pred if full_pred else 0.0
    full_rec = full_tp / full_true if full_true else 0.0
    full_f1 = (2 * full_prec * full_rec / (full_prec + full_rec)) if (full_prec + full_rec) else 0.0

    # 事件级 Indel 匹配（1-to-1 最近匹配：同类型 + 位置容差 <= 10 bp + 精确等长）
    def circ_dist(a, b, L):
        d = abs(a - b)
        return min(d, L - d) if is_circular and L > 0 else d

    def bucket_of(ln):
        if ln <= 2:
            return "1-2bp"
        if ln <= 50:
            return "3-50bp"
        return ">=100bp"

    pred_ev = parsed["events"]
    used_pred = set()
    matched_true = 0
    loc_errs = []
    bkt_tot = defaultdict(int)
    bkt_hit = defaultdict(int)
    for te in true_events:
        bkt_tot[bucket_of(te["len"])] += 1
        best_j = -1
        best_d = 10**9
        for j, pe in enumerate(pred_ev):
            if j in used_pred or pe["kind"] != te["kind"]:
                continue
            if pe["len"] != te["len"]:
                continue
            d_r = circ_dist(pe["r_pos"], te["r_pos"], Lr)
            d_q = circ_dist(pe["q_pos"], te["q_pos"], Lq)
            d = min(d_r, d_q)
            if d <= 10 and d < best_d:
                best_d = d
                best_j = j
        if best_j >= 0:
            used_pred.add(best_j)
            matched_true += 1
            loc_errs.append(best_d)
            bkt_hit[bucket_of(te["len"])] += 1

    evt_prec = matched_true / len(pred_ev) if pred_ev else (1.0 if not true_events else 0.0)
    evt_rec = matched_true / len(true_events) if true_events else (1.0 if not pred_ev else 0.0)
    evt_f1 = (2 * evt_prec * evt_rec / (evt_prec + evt_rec)) if (evt_prec + evt_rec) else 0.0
    loc_med = statistics.median(loc_errs) if loc_errs else 0.0
    loc_p95 = sorted(loc_errs)[int(0.95 * (len(loc_errs) - 1))] if loc_errs else 0.0
    bkt_rec = {k: (bkt_hit[k] / bkt_tot[k] if bkt_tot[k] else 1.0) for k in ("1-2bp", "3-50bp", ">=100bp") if bkt_tot[k] > 0}

    return {
        "base_prec": base_prec, "base_rec": base_rec, "base_f1": base_f1, "per_kind": per_kind,
        "full_prec": full_prec, "full_rec": full_rec, "full_f1": full_f1,
        "I_tot": len(pred_I), "I_tp": I_tp, "I_fpHom": I_fpHom, "I_true": true_I_tot, "I_prec": I_prec, "I_rec": I_rec,
        "D_tot": len(pred_D), "D_tp": D_tp, "D_fpHom": D_fpHom, "D_true": true_D_tot, "D_prec": D_prec, "D_rec": D_rec,
        "evt_true": len(true_events), "evt_pred": len(pred_ev), "evt_tp": matched_true,
        "evt_prec": evt_prec, "evt_rec": evt_rec, "evt_f1": evt_f1,
        "loc_med": loc_med, "loc_p95": loc_p95, "bkt_rec": bkt_rec,
    }


def evaluate_isolated_trna(parsed, truth, trna_ranges):
    """R4: 按精确 (rpos, '+', q_fwd_pos) 真值坐标核验孤立 75 bp tRNA 召回与定位精度。"""
    aligned = parsed["aligned"]
    tp_bases = set()
    fp_bases = 0
    for _, _, rpos, st, qf in aligned:
        val = truth.get((rpos, st))
        if val is not None and val[0] == qf:
            tp_bases.add((rpos, st))
        else:
            fp_bases += 1
    tot_pred = len(aligned)
    tot_true = len(truth)
    b_prec = len(tp_bases) / tot_pred if tot_pred else 0.0
    b_rec = len(tp_bases) / tot_true if tot_true else 0.0
    b_f1 = (2 * b_prec * b_rec / (b_prec + b_rec)) if (b_prec + b_rec) else 0.0

    # 元件级真值召回：每个 75 bp tRNA 要求 >= 50% 碱基精确匹配 (rpos, '+', q_fwd_pos)
    elem_hits = 0
    for s0, e0 in trna_ranges:
        cov = sum(1 for r in range(s0, e0) if (r, "+") in tp_bases)
        if cov >= (e0 - s0) * 0.5:
            elem_hits += 1
    elem_rec = elem_hits / len(trna_ranges) if trna_ranges else 0.0
    return {
        "elem_hits": elem_hits, "elem_tot": len(trna_ranges), "elem_rec": elem_rec,
        "base_prec": b_prec, "base_rec": b_rec, "base_f1": b_f1, "fp_bases": fp_bases,
    }


def run_wga(wga_bin: str, ref_fa: str, qry_fa: str, extra_args, expect_hits=True, tag: str = ""):
    """R3: 严格核查子进程退出码、必选遥测日志与预期状态，绝不吞掉异常退出。
    expect_hits=True: 阳性样例必须 core_dp>0, blocks>0, status=='ok'；
    expect_hits=False: 阴性留出验收必须 blocks==0, status=='no_hits'；
    expect_hits=None: 调参扫参阶段统计阴性误报数，仍严格断言 rc==0, replayFail==0 及状态自洽。
    """
    t0 = time.perf_counter()
    res = subprocess.run([wga_bin] + extra_args + [ref_fa, qry_fa],
                         capture_output=True, text=True)
    dt_ms = (time.perf_counter() - t0) * 1000.0
    assert res.returncode == 0, f"[{tag}] wga3 exited rc={res.returncode}\nSTDERR:\n{res.stderr}"

    meta = {
        "wall_ms": dt_ms, "cand": -1, "core_dp": -1, "rss_mb": 0.0,
        "replay_fail": -1, "blocks": -1, "status": "",
        "calib_conf": "", "calib_src": "", "shared_pairs": 0, "supp_pairs": 0,
        "target_fpr": 0.0, "full_rev_fpr": 0.0, "fpr_ratio": 0.0,
    }
    for l in res.stderr.splitlines():
        m = re.search(r"confidence=(\S+)\s+source=(\S+)\s+sharedPairs=(\d+)\s+suppPairs=(\d+)\s+minReliable=(\d+)\s+targetFPR=([\d.eE+-]+)\s+fullRevFPR=([\d.eE+-]+)\s+ratio=([\d.eE+-]+)", l)
        if m:
            meta["calib_conf"] = m.group(1)
            meta["calib_src"] = m.group(2)
            meta["shared_pairs"] = int(m.group(3))
            meta["supp_pairs"] = int(m.group(4))
            meta["target_fpr"] = float(m.group(6))
            meta["full_rev_fpr"] = float(m.group(7))
            meta["fpr_ratio"] = float(m.group(8))
        m = re.search(r"kept=(\d+)", l)
        if m:
            meta["cand"] = int(m.group(1))
        m = re.search(r"coreTested=(\d+).*replayFail=(\d+).*rss=([\d.]+)", l)
        if m:
            meta["core_dp"] = int(m.group(1))
            meta["replay_fail"] = int(m.group(2))
            meta["rss_mb"] = float(m.group(3))
        m = re.search(r"\[out\] blocks=(\d+)\s+status=(\S+)", l)
        if m:
            meta["blocks"] = int(m.group(1))
            meta["status"] = m.group(2)

    assert meta["cand"] >= 0, f"[{tag}] missing [cand] telemetry\n{res.stderr}"
    assert meta["core_dp"] >= 0, f"[{tag}] missing [ext] telemetry\n{res.stderr}"
    assert meta["replay_fail"] == 0, f"[{tag}] replayFail={meta['replay_fail']} != 0\n{res.stderr}"
    assert meta["blocks"] >= 0 and meta["status"], f"[{tag}] missing [out] telemetry\n{res.stderr}"
    if expect_hits is True:
        assert meta["core_dp"] > 0 and meta["blocks"] > 0 and meta["status"] == "ok", \
            f"[{tag}] positive case failed telemetry check: {meta}"
    elif expect_hits is False:
        assert meta["blocks"] == 0 and meta["status"] == "no_hits", \
            f"[{tag}] negative control emitted false positives or wrong status: {meta}"
    else:
        exp_st = "ok" if meta["blocks"] > 0 else "no_hits"
        assert meta["status"] == exp_st, f"[{tag}] inconsistent status vs blocks: {meta}"
    return res.returncode, res.stdout, res.stderr, meta


def run_partition_baseline(pb_bin: str, ref_fa: str, qry_fa: str, regions, scoring_args, maf_path: str, tag: str = ""):
    """R5: 运行传统“注释→拆分 CDS/IGS→逐区双段仿射 Gotoh 全局比对→拼接”基线。"""
    reg_path = maf_path + ".regions.tsv"
    with open(reg_path, "w") as f:
        for kind, rs, re_, qs, qe, st in regions:
            f.write(f"{kind}\t{rs}\t{re_}\t{qs}\t{qe}\t{st}\n")
    t0 = time.perf_counter()
    res = subprocess.run([pb_bin] + scoring_args + ["--maf", maf_path, ref_fa, qry_fa, reg_path],
                         capture_output=True, text=True)
    dt_ms = (time.perf_counter() - t0) * 1000.0
    assert res.returncode == 0, f"[{tag}] partition_baseline failed rc={res.returncode}\n{res.stderr}"
    rss = 0.0
    m = re.search(r"rss=([\d.]+)", res.stderr)
    if m:
        rss = float(m.group(1))
    return res.stdout, {"wall_ms": dt_ms, "rss_mb": rss}


def make_imperfect_regions(ann_regions, Lq: int):
    """构造现实不完美注释对照：
    1) 2 个 120 bp 微倒位未被注释，与两侧 IGS 合并为单条正链 IGS 分区；
    2) 前 10 对相邻 CDS/IGS 边界偏移 +30 bp（模拟常见自动化注释起止位点漂移）。
    """
    merged = []
    i = 0
    while i < len(ann_regions):
        if (i + 2 < len(ann_regions) and ann_regions[i][0] == "IGS" and
                ann_regions[i + 1][0] == "microInv" and ann_regions[i + 2][0] == "IGS"):
            r0 = ann_regions[i][1]
            r1 = ann_regions[i + 2][2]
            q0 = ann_regions[i][3]
            q_span = (ann_regions[i][4] - ann_regions[i][3]) + \
                     (ann_regions[i + 1][4] - ann_regions[i + 1][3]) + \
                     (ann_regions[i + 2][4] - ann_regions[i + 2][3])
            merged.append(("IGS_unannInv", r0, r1, q0, q0 + q_span, "+"))
            i += 3
        else:
            merged.append(ann_regions[i])
            i += 1
    # 模拟 10 处 CDS/IGS 边界偏移 ±30 bp（仅偏移 query 注释边界，模拟参考与目标注释边界不一致）
    out = list(merged)
    shifted = 0
    for idx in range(len(out) - 1):
        if shifted >= 10:
            break
        k1, rs1, re1, qs1, qe1, st1 = out[idx]
        k2, rs2, re2, qs2, qe2, st2 = out[idx + 1]
        if k1 == "CDS" and k2 == "IGS" and st1 == "+" and st2 == "+" and (qe1 - qs1) > 200 and (qe2 - qs2) > 200:
            shift = 30
            out[idx] = (k1, rs1, re1, qs1, qe1 + shift, st1)
            out[idx + 1] = (k2, rs2, re2, (qs2 + shift) % Lq, (qs2 + shift) % Lq + (qe2 - qs2 - shift), st2)
            shifted += 1
    return out


def write_fa(path: str, recs):
    with open(path, "w") as f:
        for name, seq in recs:
            f.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i:i+80] + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--strict-out', help='保存同一份留出集输出及双轴严格评分到新目录')
    ap.add_argument("--wga", default=os.path.join(os.path.dirname(__file__), "wga3"))
    ap.add_argument("--baseline", default=os.path.join(os.path.dirname(__file__), "partition_baseline"))
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--skip-tuning", action="store_true", help="跳过 Family T 扫参，直接按当前 wga3 默认参数评测留出集")
    ap.add_argument("--keep-tmp", action="store_true", help="保留临时工作目录供人工复查 MAF/PAF")
    args = ap.parse_args()
    if args.strict_out:
        from pathlib import Path
        from bench_strict import score
        from bench_suite import digest, table
        strict = Path(args.strict_out)
        strict.mkdir(parents=True, exist_ok=False)

    wga = args.wga
    pb = args.baseline
    th = str(args.threads)
    tmp = tempfile.mkdtemp(prefix="wga_v11_")

    def save_pair(tag, rs, qs):
        rp = os.path.join(tmp, f"{tag}_r.fa")
        qp = os.path.join(tmp, f"{tag}_q.fa")
        write_fa(rp, [(f"{tag}_ref", rs)])
        write_fa(qp, [(f"{tag}_qry", qs)])
        return rp, qp

    # =========================================================================
    # 1. 构建调参集 Family T（含 1-2 bp 短 indel 与 70%/75%/85% AT 阴性对照）
    # =========================================================================
    print("=== [R1-T] 构建独立调参集 Family T (seed 1001..1006，含 1-2 bp 短 indel) ===")
    t_mid_r, t_mid_q, t_mid_tr, _, t_mid_ev = build_plastome_case(1001, 0.10, 0.25, 0.20, inv_ssc=True, rot=40000, short_indels=True)
    t_hi_r, t_hi_q, t_hi_tr, _, t_hi_ev = build_plastome_case(1002, 0.20, 0.35, 0.25, inv_ssc=True, rot=60000, short_indels=True)
    t_mt_r, t_mt_q, t_mt_tr, t_mt_ev = build_mitogenome_case(1003, at_frac=0.80, sub_rate=0.20, short_indels=True)
    t_iso_r, t_iso_q, t_iso_tr, t_iso_rng = build_isolated_trna_case(1004, n_trna=20, div=0.20)
    rng_neg = random.Random(1005)
    t_neg70 = save_pair("T_neg70", gen_seq(rng_neg, 153000, 0.70), gen_seq(rng_neg, 153000, 0.70))
    rng_neg85 = random.Random(1006)
    t_neg85 = save_pair("T_neg85", gen_seq(rng_neg85, 60000, 0.85), gen_seq(rng_neg85, 60000, 0.85))

    T_MID = save_pair("T_cp_mid", t_mid_r, t_mid_q)
    T_HI = save_pair("T_cp_high", t_hi_r, t_hi_q)
    T_MT = save_pair("T_mt16k", t_mt_r, t_mt_q)
    T_ISO = save_pair("T_iso_trna", t_iso_r, t_iso_q)

    # =========================================================================
    # 2. 调参集 Family T 联合扫参（含 Base F1 + FullCol F1 + Indel Evt F1 + 1-2bp 召回 + 85% AT 阴性）
    # =========================================================================
    chosen_args = []
    chosen_scoring = ["--match", "3", "--mismatch", "4", "--gap-open", "18", "--gap-ext", "3", "--gap-open2", "42", "--gap-ext2", "1"]

    if not args.skip_tuning:
        print("\n=== [R1-Tuning] Family T 联合打分与空位参数扫参 (严格亚临界矩阵 B/A >= 1.33) ===")
        base = ["--circular", "-t", th, "--assign", "1to1", "--mod", "1", "--far-mode", "emp", "--fpr", "5e-3",
                "--core-id", "0.55", "--min-len", "60", "--min-block-id", "0.55"]
        sweep_configs = [
            # (name, extra_args)  — core-score 按 match 等比例缩放 (20*match: A=2 -> 40, A=3 -> 60)
            ("v1_A2_B3_O4E2_z180",  ["--match","2","--mismatch","3","--gap-open","4","--gap-ext","2","--gap-open2","24","--gap-ext2","1","-z","180","--core-score","40"]),
            ("A2_B3_O6E2_z180",     ["--match","2","--mismatch","3","--gap-open","6","--gap-ext","2","--gap-open2","24","--gap-ext2","1","-z","180","--core-score","40"]),
            ("A2_B3_O8E2_z240",     ["--match","2","--mismatch","3","--gap-open","8","--gap-ext","2","--gap-open2","24","--gap-ext2","1","-z","240","--core-score","40"]),
            ("A2_B3_O10E2_z240",    ["--match","2","--mismatch","3","--gap-open","10","--gap-ext","2","--gap-open2","26","--gap-ext2","1","-z","240","--core-score","40"]),
            ("A2_B3_O12E2_z240",    ["--match","2","--mismatch","3","--gap-open","12","--gap-ext","2","--gap-open2","28","--gap-ext2","1","-z","240","--core-score","40"]),
            ("A3_B4_O12E3_z270",    ["--match","3","--mismatch","4","--gap-open","12","--gap-ext","3","--gap-open2","36","--gap-ext2","1","-z","270","--core-score","60"]),
            ("A3_B4_O14E3_z270",    ["--match","3","--mismatch","4","--gap-open","14","--gap-ext","3","--gap-open2","36","--gap-ext2","1","-z","270","--core-score","60"]),
            ("A3_B4_O16E3_z270",    ["--match","3","--mismatch","4","--gap-open","16","--gap-ext","3","--gap-open2","38","--gap-ext2","1","-z","270","--core-score","60"]),
            ("A3_B4_O16E3_z360",    ["--match","3","--mismatch","4","--gap-open","16","--gap-ext","3","--gap-open2","38","--gap-ext2","1","-z","360","--core-score","60"]),
            ("A3_B4_O18E3_z270",    ["--match","3","--mismatch","4","--gap-open","18","--gap-ext","3","--gap-open2","42","--gap-ext2","1","-z","270","--core-score","60"]),
        ]
        print(f"{'Config':<22} | {'MidF1':>6} {'HiF1':>6} {'MTF1':>6} | {'HiFull':>6} {'HiEvtF1':>7} {'Hi_fpI':>6} {'1-2bp':>6} {'mInv':>5} | {'IsoEl':>6} {'IsoP':>6} | {'NegFP':>5} {'Time':>5}")
        print("-" * 124)

        best_obj = -1e9
        best_cfg = None
        for cname, cargs in sweep_configs:
            _, out_m, _, mm = run_wga(wga, T_MID[0], T_MID[1], base + cargs, True, f"{cname}:T_MID")
            em = evaluate_alignment(parse_paf_full(out_m), t_mid_tr, t_mid_ev, len(t_mid_r), len(t_mid_q))

            _, out_h, _, mh = run_wga(wga, T_HI[0], T_HI[1], base + cargs, True, f"{cname}:T_HI")
            eh = evaluate_alignment(parse_paf_full(out_h), t_hi_tr, t_hi_ev, len(t_hi_r), len(t_hi_q))

            _, out_mt, _, mmt = run_wga(wga, T_MT[0], T_MT[1], base + cargs, True, f"{cname}:T_MT")
            emt = evaluate_alignment(parse_paf_full(out_mt), t_mt_tr, t_mt_ev, len(t_mt_r), len(t_mt_q))

            _, out_iso, _, _ = run_wga(wga, T_ISO[0], T_ISO[1], ["--linear", "-t", th, "--assign", "1to1",
                                       "--mod", "1", "--far-mode", "emp", "--fpr", "5e-3",
                                       "--core-id", "0.55", "--min-len", "60", "--min-block-id", "0.55"] + cargs,
                                       True, f"{cname}:T_ISO")
            eiso = evaluate_isolated_trna(parse_paf_full(out_iso), t_iso_tr, t_iso_rng)

            # 双阴性对照（70% AT 153k + 85% AT 60k）：扫参阶段记录真实 FP 数并严格核查 rc==0 / replayFail==0
            _, out_n70, _, mn70 = run_wga(wga, t_neg70[0], t_neg70[1], base + cargs, None, f"{cname}:T_NEG70")
            _, out_n85, _, mn85 = run_wga(wga, t_neg85[0], t_neg85[1], base + cargs, None, f"{cname}:T_NEG85")
            neg_fp = mn70["blocks"] + mn85["blocks"]

            rec12 = 0.5 * (em["bkt_rec"].get("1-2bp", 1.0) + eh["bkt_rec"].get("1-2bp", 1.0))
            minv_avg = 0.5 * (em["per_kind"].get("microInv", 0.0) + eh["per_kind"].get("microInv", 0.0))
            tot_s = (mm["wall_ms"] + mh["wall_ms"] + mmt["wall_ms"]) / 1000.0

            print(f"{cname:<22} | {em['base_f1']:6.4f} {eh['base_f1']:6.4f} {emt['base_f1']:6.4f} | "
                  f"{eh['full_f1']:6.4f} {eh['evt_f1']:7.4f} {eh['I_fpHom']:6d} {rec12:6.3f} {minv_avg:5.3f} | "
                  f"{eiso['elem_rec']:6.2%} {eiso['base_prec']:6.3f} | {neg_fp:5d} {tot_s:5.2f}")

            # 联合目标：零阴性误报 + 全列 F1 + 事件级 Indel F1 + 1-2bp 召回 + 微倒位 + 孤立 tRNA
            avg_full = (em["full_f1"] + eh["full_f1"] + emt["full_f1"]) / 3.0
            avg_evt = (em["evt_f1"] + eh["evt_f1"] + emt["evt_f1"]) / 3.0
            obj = 0.45 * avg_full + 0.35 * avg_evt + 0.10 * rec12 + 0.05 * minv_avg + 0.05 * eiso["base_f1"] - 1.0 * neg_fp
            if obj > best_obj:
                best_obj = obj
                best_cfg = (cname, cargs)

        print(f"\n>>> Family T 联合扫参胜出配置: {best_cfg[0]} (obj={best_obj:.4f})")
        print(f"    参数: {' '.join(best_cfg[1])}")
        chosen_args = ["--mod", "1", "--far-mode", "emp", "--fpr", "5e-3",
                       "--core-id", "0.55", "--min-len", "60", "--min-block-id", "0.55"] + best_cfg[1]
        # Extract scoring args (without -z and --core-score) for partition_baseline
        skip_flags = {"-z", "--core-score"}
        chosen_scoring = []
        idx = 0
        while idx < len(best_cfg[1]):
            if best_cfg[1][idx] in skip_flags:
                idx += 2
            else:
                chosen_scoring.append(best_cfg[1][idx])
                idx += 1
    else:
        print("\n>>> --skip-tuning: 使用 wga3 当前内建默认参数评测留出集")

    # =========================================================================
    # 3. 冻结留出集 Family H (seed 9001..9007) + 全新未见留出集 Family H2 (seed 9501..9505)
    # =========================================================================
    print("\n=== [R1-HeldOut] 冻结留出集 Family H 与全新未见留出集 Family H2 验收评测 ===")
    h_low_r, h_low_q, h_low_tr, h_low_ann, h_low_ev = build_plastome_case(9001, 0.04, 0.12, 0.08, inv_ssc=False, rot=35000, short_indels=False)
    h_mid_r, h_mid_q, h_mid_tr, h_mid_ann, h_mid_ev = build_plastome_case(9002, 0.12, 0.28, 0.20, inv_ssc=True, rot=50000, short_indels=False)
    h_hi_r, h_hi_q, h_hi_tr, h_hi_ann, h_hi_ev = build_plastome_case(9003, 0.22, 0.38, 0.25, inv_ssc=True, rot=25000, short_indels=False)
    h_exp_r, h_exp_q, h_exp_tr, h_exp_ann, h_exp_ev = build_plastome_case(9004, 0.10, 0.24, 0.18, inv_ssc=True, rot=15000, full_rc=True, ir_expand=3000, short_indels=False)
    h_mt_r, h_mt_q, h_mt_tr, h_mt_ev = build_mitogenome_case(9005, at_frac=0.82, sub_rate=0.22, short_indels=False)
    rng_hn = random.Random(9006)
    h_neg_r, h_neg_q = gen_seq(rng_hn, 153000, 0.72), gen_seq(rng_hn, 153000, 0.72)

    # 全新未见留出集 Family H2（含 1-2 bp 短 indel、邻近异号 indel 对及 85% AT 阴性对照）
    h2_mid_r, h2_mid_q, h2_mid_tr, h2_mid_ann, h2_mid_ev = build_plastome_case(9501, 0.12, 0.28, 0.20, inv_ssc=True, rot=42000, short_indels=True)
    h2_hi_r, h2_hi_q, h2_hi_tr, h2_hi_ann, h2_hi_ev = build_plastome_case(9502, 0.20, 0.36, 0.24, inv_ssc=True, rot=77000, short_indels=True)
    h2_mt_r, h2_mt_q, h2_mt_tr, h2_mt_ev = build_mitogenome_case(9503, at_frac=0.82, sub_rate=0.22, short_indels=True)
    h2_iso_r, h2_iso_q, h2_iso_tr, h2_iso_rng = build_isolated_trna_case(9504, n_trna=20, div=0.20)
    rng_h2n = random.Random(9505)
    h2_neg85_r, h2_neg85_q = gen_seq(rng_h2n, 80000, 0.85), gen_seq(rng_h2n, 80000, 0.85)

    held_cases = [
        ("H_cp_low(4%/12%)",     "H_cp_low",   h_low_r,   h_low_q,   h_low_tr,   h_low_ev,   h_low_ann,   0,    True),
        ("H_cp_mid(12%/28%)",    "H_cp_mid",   h_mid_r,   h_mid_q,   h_mid_tr,   h_mid_ev,   h_mid_ann,   0,    True),
        ("H_cp_high(22%/38%)",   "H_cp_high",  h_hi_r,    h_hi_q,    h_hi_tr,    h_hi_ev,    h_hi_ann,    0,    True),
        ("H_cp_IRexp+RC",        "H_cp_exp",   h_exp_r,   h_exp_q,   h_exp_tr,   h_exp_ev,   h_exp_ann,   3000, True),
        ("H_mt16k(82%AT,22%)",   "H_mt16k",    h_mt_r,    h_mt_q,    h_mt_tr,    h_mt_ev,    None,        0,    True),
        ("H_neg_ctrl(153k,72%)", "H_neg",      h_neg_r,   h_neg_q,   None,       [],         None,        0,    False),
        ("H2_cp_mid(+1-2bp)",    "H2_cp_mid",  h2_mid_r,  h2_mid_q,  h2_mid_tr,  h2_mid_ev,  h2_mid_ann,  0,    True),
        ("H2_cp_high(+1-2bp)",   "H2_cp_high", h2_hi_r,   h2_hi_q,   h2_hi_tr,   h2_hi_ev,   h2_hi_ann,   0,    True),
        ("H2_mt16k(+1-2bp)",     "H2_mt16k",   h2_mt_r,   h2_mt_q,   h2_mt_tr,   h2_mt_ev,   None,        0,    True),
        ("H2_neg_ctrl(80k,85%)", "H2_neg85",   h2_neg85_r, h2_neg85_q, None,     [],         None,        0,    False),
    ]

    print(f"{'HeldOut Case':<21} | {'BaseF1':>6} {'FullF1':>6} | {'I(tp/fpH/tr)':>14} {'D(tp/fpH/tr)':>14} | {'EvtF1':>6} {'LocM/95':>7} {'1-2bp':>5} {'mInv':>5} | {'RSS':>5} {'ms':>5}")
    print("-" * 124)

    saved_for_baseline = {}
    for label, tag, rs, qs, tr, evs, ann, irexp, expect_hits in held_cases:
        rp, qp = save_pair(tag, rs, qs)
        maf_f = os.path.join(tmp, f"{tag}.maf")
        msa_f = os.path.join(tmp, f"{tag}.msa.fa")
        _, out, err, meta = run_wga(wga, rp, qp, ["--circular", "-t", th, "--assign", "1to1", "--maf", maf_f, "--msa", msa_f] + chosen_args,
                                  expect_hits=expect_hits, tag=tag)
        parsed = parse_paf_full(out)
        _, maf_I, maf_D = verify_maf_gap_counts(maf_f, f"{tag}_ref", f"{tag}_qry")
        assert maf_I == len(parsed["I_bases"]) and maf_D == len(parsed["D_bases"]), \
            f"[{tag}] MAF vs PAF gap mismatch: MAF=({maf_I},{maf_D}) PAF=({len(parsed['I_bases'])},{len(parsed['D_bases'])})"

        if args.strict_out:
            (strict/f'{tag}.paf').write_text(out)
            (strict/f'{tag}.err').write_text(err)
            (strict/f'{tag}.maf').write_bytes(Path(maf_f).read_bytes())
            table(strict/'held.tsv', 'sample status blocks replay_fail threads wga_sha256 ref_sha256 qry_sha256',
                  [tag, meta['status'], meta['blocks'], meta['replay_fail'], th, digest(Path(wga)), digest(Path(rp)), digest(Path(qp))])
        if not expect_hits:
            print(f"{label:<21} | {'PASS(FP=0, rc=0, status=no_hits)':<65} | {meta['rss_mb']:5.1f} {meta['wall_ms']:5.0f}")
            continue

        ev = evaluate_alignment(parsed, tr, evs, len(rs), len(qs), True, irexp)
        if args.strict_out:
            score(tag, rs, qs, tr, evs, out, maf_f, ev, strict, parsed)
        r12 = f"{ev['bkt_rec']['1-2bp']:5.3f}" if "1-2bp" in ev["bkt_rec"] else "    -"
        mi = f"{ev['per_kind']['microInv']:5.3f}" if "microInv" in ev["per_kind"] else "    -"
        i_str = f"{ev['I_tp']}/{ev['I_fpHom']}/{ev['I_true']}"
        d_str = f"{ev['D_tp']}/{ev['D_fpHom']}/{ev['D_true']}"
        loc_s = f"{ev['loc_med']:.0f}/{ev['loc_p95']:.0f}"
        print(f"{label:<21} | {ev['base_f1']:6.4f} {ev['full_f1']:6.4f} | {i_str:>14} {d_str:>14} | "
              f"{ev['evt_f1']:6.4f} {loc_s:>7} {r12} {mi} | {meta['rss_mb']:5.1f} {meta['wall_ms']:5.0f}")
        if tag in ("H_cp_low", "H_cp_mid", "H_cp_high", "H2_cp_mid", "H2_cp_high"):
            saved_for_baseline[tag] = (label, rp, qp, rs, qs, tr, evs, ann, ev, meta, maf_I, msa_f)

    # H2 孤立 tRNA 严格坐标真值评测（R4）
    rp_iso, qp_iso = save_pair("H2_iso_trna", h2_iso_r, h2_iso_q)
    _, out_h2iso, _, meta_h2iso = run_wga(wga, rp_iso, qp_iso, ["--linear", "-t", th, "--assign", "1to1"] + chosen_args, True, "H2_iso_trna")
    e_h2iso = evaluate_isolated_trna(parse_paf_full(out_h2iso), h2_iso_tr, h2_iso_rng)
    print(f"\n[H2_iso_trna 精确真值坐标核查] elemRec={e_h2iso['elem_hits']}/{e_h2iso['elem_tot']} ({e_h2iso['elem_rec']:.1%}) "
          f"basePrec={e_h2iso['base_prec']:.4f} baseRec={e_h2iso['base_rec']:.4f} baseF1={e_h2iso['base_f1']:.4f} "
          f"fpBases={e_h2iso['fp_bases']} rss={meta_h2iso['rss_mb']:.1f}MB time={meta_h2iso['wall_ms']:.0f}ms")

    # H_cp_draft 混合拓扑（--circular-ref）验收
    hd_r, hd_q, _, _, _ = build_plastome_case(9007, 0.10, 0.25, 0.18, inv_ssc=True, rot=0, short_indels=False)
    draft_contigs = [
        ("ctg_origin", hd_q[144000:] + hd_q[:10000]),
        ("ctg_lsc",    hd_q[15000:75000]),
        ("ctg_iso_ir", hd_q[85000:110000]),
        ("ctg_ssc",    hd_q[112000:126000]),
    ]
    hd_ref_fa = os.path.join(tmp, "H_draft_r.fa")
    hd_qry_fa = os.path.join(tmp, "H_draft_q.fa")
    write_fa(hd_ref_fa, [("H_cp_ref", hd_r)])
    write_fa(hd_qry_fa, draft_contigs)
    _, out_d, _, meta_d = run_wga(wga, hd_ref_fa, hd_qry_fa, ["--circular-ref", "-t", th, "--assign", "1to1", "--secondary"] + chosen_args, True, "H_cp_draft")
    iso_ambig_ok = any(l.split("\t")[0] == "ctg_iso_ir" and l.split("\t")[11] == "0" and "am:i:1" in l for l in out_d.splitlines())
    origin_split_ok = any(l.split("\t")[0] == "ctg_origin" and "bg:i:" in l and "tp:A:P" in l for l in out_d.splitlines())
    print(f"[H_cp_draft --circular-ref] origin_split_primary={origin_split_ok} iso_IR_flagged_ambig={iso_ambig_ok} "
          f"replayFail={meta_d['replay_fail']} rss={meta_d['rss_mb']:.1f}MB time={meta_d['wall_ms']:.0f}ms")
    assert origin_split_ok and iso_ambig_ok

    # =========================================================================
    # 4. R2 跨长度 × 跨 AT rev(Ref) 校准评估矩阵与短元件召回
    # =========================================================================
    print("\n=== [R2-Calib] 跨长度 × 跨 AT rev(Ref) 零假设校准评估 (--fpr 5e-3) ===")
    print(f"{'Len':>7} {'AT%':>4} | {'Conf':<14} {'Source':<12} {'Shared':>8} {'Supp':>6} | {'TgtFPR':>7} {'EmpFPR':>8} {'Ratio':>6} | {'tRNA75':>6} {'sCDS150':>7} {'BaseF1':>6}")
    print("-" * 112)
    cseed = 7100
    for L in (5000, 16000, 50000, 153000):
        for at in (0.50, 0.70, 0.82):
            cseed += 1
            cr, cq, ctr = build_short_calib_case(cseed, L, at, div=0.20)
            crp, cqp = save_pair(f"cal_{L}_{int(at*100)}", cr, cq)
            _, cout, _, cm = run_wga(wga, crp, cqp, ["--circular", "-t", th, "--assign", "1to1"] + chosen_args, True, f"cal_{L}_{int(at*100)}")
            cev = evaluate_alignment(parse_paf_full(cout), ctr, [], len(cr), len(cq), True)
            print(f"{L:7d} {int(at*100):3d}% | {cm['calib_conf']:<14} {cm['calib_src']:<12} {cm['shared_pairs']:8d} {cm['supp_pairs']:6d} | "
                  f"{cm['target_fpr']:7.4f} {cm['full_rev_fpr']:8.5f} {cm['fpr_ratio']:6.2f} | "
                  f"{cev['per_kind'].get('tRNA75', 0.0):6.3f} {cev['per_kind'].get('sCDS150', 0.0):7.3f} {cev['base_f1']:6.4f}")

    # =========================================================================
    # 5. R5 与传统“注释→拆分 CDS/IGS→逐区 Gotoh 全局比对→拼接”基线实跑对拍
    # =========================================================================
    print("\n=== [R5-Baseline] 留出集上实跑传统注释分区基线 vs 无注释 wga3 同口径对拍 ===")
    classic_scoring = ["--match", "2", "--mismatch", "3", "--gap-open", "6", "--gap-ext", "1", "--gap-open2", "24", "--gap-ext2", "1"]
    print(f"{'Case & Method':<34} | {'BaseF1':>6} {'FullF1':>6} | {'I_Prec':>6} {'D_Prec':>6} {'fpHomI':>6} | {'EvtF1':>6} {'LocM':>4} {'mInv':>5} | {'MAF_I':>5} {'RSS':>5} {'ms':>5}")
    print("-" * 124)

    for tag in ("H_cp_low", "H_cp_mid", "H_cp_high", "H2_cp_mid", "H2_cp_high"):
        label, rp, qp, rs, qs, tr, evs, ann, wga_ev, wga_meta, wga_maf_I, _ = saved_for_baseline[tag]
        print(f"{tag + ' | wga3 (无注释)':<34} | {wga_ev['base_f1']:6.4f} {wga_ev['full_f1']:6.4f} | "
              f"{wga_ev['I_prec']:6.3f} {wga_ev['D_prec']:6.3f} {wga_ev['I_fpHom']:6d} | "
              f"{wga_ev['evt_f1']:6.4f} {wga_ev['loc_med']:4.0f} {wga_ev['per_kind'].get('microInv', 0.0):5.3f} | "
              f"{wga_maf_I:5d} {wga_meta['rss_mb']:5.1f} {wga_meta['wall_ms']:5.0f}")

        # (a) Oracle Partitioned Baseline (Same Scoring)
        maf_o1 = os.path.join(tmp, f"{tag}_oracle_same.maf")
        out_o1, meta_o1 = run_partition_baseline(pb, rp, qp, ann, chosen_scoring, maf_o1, f"{tag}:oracle_same")
        p_o1 = parse_paf_full(out_o1)
        _, mafI_o1, mafD_o1 = verify_maf_gap_counts(maf_o1, f"{tag}_ref", f"{tag}_qry")
        assert mafI_o1 == len(p_o1["I_bases"]) and mafD_o1 == len(p_o1["D_bases"])
        ev_o1 = evaluate_alignment(p_o1, tr, evs, len(rs), len(qs), True)
        print(f"{tag + ' | Oracle分区(同打分)':<34} | {ev_o1['base_f1']:6.4f} {ev_o1['full_f1']:6.4f} | "
              f"{ev_o1['I_prec']:6.3f} {ev_o1['D_prec']:6.3f} {ev_o1['I_fpHom']:6d} | "
              f"{ev_o1['evt_f1']:6.4f} {ev_o1['loc_med']:4.0f} {ev_o1['per_kind'].get('microInv', 0.0):5.3f} | "
              f"{mafI_o1:5d} {meta_o1['rss_mb']:5.1f} {meta_o1['wall_ms']:5.0f}")

        # (b) Oracle Partitioned Baseline (Classic Affine A=2,B=3,O=6,E=1)
        maf_o2 = os.path.join(tmp, f"{tag}_oracle_classic.maf")
        out_o2, meta_o2 = run_partition_baseline(pb, rp, qp, ann, classic_scoring, maf_o2, f"{tag}:oracle_classic")
        p_o2 = parse_paf_full(out_o2)
        _, mafI_o2, _ = verify_maf_gap_counts(maf_o2, f"{tag}_ref", f"{tag}_qry")
        ev_o2 = evaluate_alignment(p_o2, tr, evs, len(rs), len(qs), True)
        print(f"{tag + ' | Oracle分区(经典仿射)':<34} | {ev_o2['base_f1']:6.4f} {ev_o2['full_f1']:6.4f} | "
              f"{ev_o2['I_prec']:6.3f} {ev_o2['D_prec']:6.3f} {ev_o2['I_fpHom']:6d} | "
              f"{ev_o2['evt_f1']:6.4f} {ev_o2['loc_med']:4.0f} {ev_o2['per_kind'].get('microInv', 0.0):5.3f} | "
              f"{mafI_o2:5d} {meta_o2['rss_mb']:5.1f} {meta_o2['wall_ms']:5.0f}")

        # (c) Imperfect-Annotation Partitioned Baseline (2 unannotated microInv + 10 shifted boundaries)
        imp_ann = make_imperfect_regions(ann, len(qs))
        maf_imp = os.path.join(tmp, f"{tag}_imperfect.maf")
        out_imp, meta_imp = run_partition_baseline(pb, rp, qp, imp_ann, chosen_scoring, maf_imp, f"{tag}:imperfect")
        p_imp = parse_paf_full(out_imp)
        _, mafI_imp, _ = verify_maf_gap_counts(maf_imp, f"{tag}_ref", f"{tag}_qry")
        ev_imp = evaluate_alignment(p_imp, tr, evs, len(rs), len(qs), True)
        print(f"{tag + ' | 不完美注释分区':<34} | {ev_imp['base_f1']:6.4f} {ev_imp['full_f1']:6.4f} | "
              f"{ev_imp['I_prec']:6.3f} {ev_imp['D_prec']:6.3f} {ev_imp['I_fpHom']:6d} | "
              f"{ev_imp['evt_f1']:6.4f} {ev_imp['loc_med']:4.0f} {ev_imp['per_kind'].get('microInv', 0.0):5.3f} | "
              f"{mafI_imp:5d} {meta_imp['rss_mb']:5.1f} {meta_imp['wall_ms']:5.0f}")
        print("-" * 124)

    if args.keep_tmp:
        print(f"\n[tmp kept at {tmp}]")
    else:
        shutil.rmtree(tmp, ignore_errors=True)
    print("\n[V1.1 BENCHMARK COMPLETE]")


if __name__ == "__main__":
    main()
