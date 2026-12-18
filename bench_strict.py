"""Independent PAF/MAF replay and two-axis, one-to-one event scoring."""

import re
from collections import Counter, defaultdict
from dataclasses import dataclass, replace
from pathlib import Path

import networkx as nx
from Bio.Seq import reverse_complement


@dataclass(frozen=True)
class Event:
    ref: str
    qry: str
    strand: str
    kind: str
    r: int
    q: int
    length: int

    def columns(self, lr, lq):
        for i in range(self.length):
            yield replace(
                self,
                length=1,
                r=(self.r + i) % lr if self.kind == "D" else self.r,
                q=(self.q + i) % lq if self.kind == "I" else self.q,
            )


def match(truth, pred, lr=None, lq=None, k=10):
    def dist(x, y, n):
        d = abs(x - y)
        return min(d, n - d) if n else d

    g = nx.Graph()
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
            d = max(dist(a.r, b.r, lr), dist(a.q, b.q, lq))
            if d <= k:
                g.add_edge(i, ~j, weight=k - d)
    return {
        max(i, j): ~min(i, j) for i, j in nx.max_weight_matching(g, maxcardinality=True)
    }


def replay(text, refs, qrys, circular=(True, True), maf=None):
    events = []
    split = defaultdict(list)
    rows = []
    spans = defaultdict(list)
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 12:
            raise ValueError("truncated PAF")
        tags = {t[:5]: t[5:] for t in f[12:]}
        if tags.get("tp:A:", "P") != "P":
            continue
        qn, st, rn = f[0], f[4], f[5]
        lq, qs, qe, lr, rs, re_, nm, al = map(int, [*f[1:4], *f[6:11]])
        cg = tags.get("cg:Z:", "")
        if not (
            st in ("+", "-")
            and 0 <= rs <= re_ <= lr == len(refs[rn])
            and 0 <= qs <= qe <= lq == len(qrys[qn])
            and re.fullmatch(r"([1-9]\d*[=XIDM])+", cg)
        ):
            raise ValueError("invalid PAF coordinates or CIGAR")
        ref = refs[rn]
        spans[0, rn].append((rs, re_))
        spans[1, qn].append((qs, qe))
        qry = qrys[qn] if st == "+" else reverse_complement(qrys[qn])
        r, q = rs, qs if st == "+" else lq - qe
        ar, aq = [], []
        ops = re.findall(r"(\d+)([=XIDM])", cg)
        matches = 0
        for index, (n, op) in enumerate(ops):
            n = int(n)
            x = "-" * n if op == "I" else ref[r : r + n]
            y = "-" * n if op == "D" else qry[q : q + n]
            ar.append(x)
            aq.append(y)
            if op in "ID":
                qf = q if st == "+" else lq - q - (n if op == "I" else 0)
                e = Event(
                    rn,
                    qn,
                    st,
                    op,
                    r % lr if circular[0] else r,
                    qf % lq if circular[1] else qf,
                    n,
                )
                if "bg:i:" in tags and index in (0, len(ops) - 1):
                    split[rn, qn, st, op, tags["bg:i:"]].append(e)
                else:
                    events.append(e)
            else:
                m = sum(a == b and a in "ACGT" for a, b in zip(x, y))
                if (op == "=" and m != n) or (op == "X" and m):
                    raise ValueError("CIGAR mismatch")
                matches += m
            r += n if op != "I" else 0
            q += n if op != "D" else 0
        if (r, q, matches, len("".join(ar))) != (
            re_,
            qe if st == "+" else lq - qs,
            nm,
            al,
        ):
            raise ValueError("inconsistent PAF spans or counts")
        rows.extend(
            [
                f"s {rn} {rs} {re_ - rs} + {lr} {''.join(ar)}",
                f"s {qn} {qs if st == '+' else lq - qe} {qe - qs} {st} {lq} {''.join(aq)}",
            ]
        )
    for intervals in spans.values():
        last = 0
        for start, end in sorted(intervals):
            if start == end:
                continue
            if start < last:
                raise ValueError("overlapping 1to1 primary blocks")
            last = end
    if maf and rows != [
        " ".join(line.split())
        for line in Path(maf).read_text().splitlines()
        if line.split()[:1] == ["s"]
    ]:
        raise ValueError("MAF column mismatch")
    for group in split.values():
        for a in group[:]:
            if a not in group:
                continue
            for b in group[:]:
                if a == b:
                    continue
                if (
                    a.kind == "I"
                    and circular[1]
                    and a.r == b.r
                    and a.q + a.length == len(qrys[a.qry])
                    and b.q == 0
                ) or (
                    a.kind == "D"
                    and circular[0]
                    and a.q == b.q
                    and a.r + a.length == len(refs[a.ref])
                    and b.r == 0
                ):
                    group.remove(a)
                    group.remove(b)
                    events.append(replace(a, length=a.length + b.length))
                    break
        events.extend(group)
    return events


def score(tag, rs, qs, tr, evs, text, maf, legacy, folder, parsed):
    from bench_suite import table

    rn, qn = tag + "_ref", tag + "_qry"
    lr, lq = len(rs), len(qs)
    pred = replay(text, {rn: rs}, {qn: qs}, maf=maf)
    truth = []
    for e in evs:
        r = e["r_pos"]
        (strand,) = [s for s in "+-" if (r - 1, s) in tr]
        truth.append(Event(rn, qn, strand, e["kind"], r, e["q_pos"], e["len"]))

    def cols(events):
        return Counter(c for e in events for c in e.columns(lr, lq))

    a, b = cols(truth), cols(pred)
    correct = {
        (x, st)
        for ref, qry, x, st, y in parsed["aligned"]
        if ref == rn and qry == qn and tr.get((x, st), (None,))[0] == y
    }
    tp = len(correct)
    denom = len(tr) + sum(a.values()) + sum(b.values()) + len(parsed["aligned"])
    full = 2 * (tp + sum((a & b).values())) / denom
    for k in [0, 2, 10]:
        hits = match(truth, pred, lr, lq, k)
        total = len(truth) + len(pred)
        table(
            folder / "strict.tsv",
            "sample tolerance base_f1 legacy_full strict_full legacy_evt strict_evt tp fp fn",
            [
                tag,
                k,
                legacy["base_f1"],
                legacy["full_f1"],
                full,
                legacy["evt_f1"],
                2 * len(hits) / total if total else None,
                len(hits),
                len(pred) - len(hits),
                len(truth) - len(hits),
            ],
        )
        for i, e in enumerate(truth):
            bucket = next((b for b in [2, 50, 99, 499, 1000] if e.length <= b), ">1000")
            p = pred[hits[i]] if i in hits else None
            table(
                folder / "events.tsv",
                "sample tolerance type strand length upper_bound r q pred_r pred_q",
                [
                    tag,
                    k,
                    e.kind,
                    e.strand,
                    e.length,
                    bucket,
                    e.r,
                    e.q,
                    p.r if p else None,
                    p.q if p else None,
                ],
            )
