"""Offline H12 indel probe for a development tree archive (no engine runs).

Order: query ID, PAF row, then CIGAR column. A candidate is the cluster of
indels between successive >=12-base exact runs, including the nearest 12 bases
of each anchor. The first eligible window owns its anchors. All coordinates
are zero-based, half-open; q_oriented follows the CIGAR, q follows raw FASTA.
Mismatches are X columns, not errors against simulated truth.
"""

import argparse
import json
import re
from collections import Counter
from functools import lru_cache
from itertools import groupby, islice
from pathlib import Path

from Bio.Seq import reverse_complement

from bench_report import records
from bench_suite import ROOT, Run, digest, pair_command, read, table
from wga_star import select_reference

ARCHIVE = ROOT / "bench_runs/v13_suite_test/score_step2_20261218_20leaf"
ANCHOR = 12
LIMIT = 96
TARGET = 200
SKIPS = ("ambiguous", "origin", "block_edge", "over_budget", "non_acgt", "repeat", "overlap")


def penalty(n):
    # wga3 Opt defaults, NOT the test defaults in AlignParams.
    return min(18 + 3 * n, 42 + n)


def score(path):
    return 3 * path.count("=") - 4 * path.count("X") - sum(
        penalty(len(m[0])) for m in re.finditer("I+|D+", path)
    )


def cigar(path):
    return "".join(f"{sum(1 for _ in run)}{op}" for op, run in groupby(path))


def optimal(ref, qry, old):
    """Exact two-piece Gotoh, fixed ends, no band or drop.

    Only H needs the full matrix. Trace optimal edges by *whole* gap length
    so that both affine pieces at length 12 do not create a spurious tie.
    Keep two distinct witnesses per paired-column count, preferring fewer X:
    a single arbitrary traceback could miss a non-deleting improvement.
    """
    m, n = len(ref), len(qry)
    h = [[0] * (n + 1) for _ in range(m + 1)]
    costs = [0] + [penalty(k) for k in range(1, max(m, n) + 1)]
    h[0] = [-cost for cost in costs[: n + 1]]
    d1 = [-10**9] * (n + 1)
    d2 = d1.copy()
    for i, a in enumerate(ref, 1):
        prev, row = h[i - 1], h[i]
        row[0] = -costs[i]
        i1 = i2 = -10**9
        for j, b in enumerate(qry, 1):
            d1[j] = max(prev[j] - 21, d1[j] - 3)
            d2[j] = max(prev[j] - 43, d2[j] - 1)
            i1 = max(row[j - 1] - 21, i1 - 3)
            i2 = max(row[j - 1] - 43, i2 - 1)
            row[j] = max(prev[j - 1] + (3 if a == b else -4), d1[j], d2[j], i1, i2)

    @lru_cache(None)
    def trace(i, j):
        if not i or not j:
            return [(0, 0, "D" * i + "I" * j)]
        best = h[i][j]
        paths = []
        same = ref[i - 1] == qry[j - 1]
        if best == h[i - 1][j - 1] + (3 if same else -4):
            paths.extend((p + 1, x + int(not same), s + ("=" if same else "X"))
                         for p, x, s in trace(i - 1, j - 1))
        for k in range(1, i + 1):
            if best == h[i - k][j] - costs[k]:
                paths.extend((p, x, s + "D" * k) for p, x, s in trace(i - k, j))
        for k in range(1, j + 1):
            if best == h[i][j - k] - costs[k]:
                paths.extend((p, x, s + "I" * k) for p, x, s in trace(i, j - k))
        if len(paths) <= 2:
            return paths
        return [item for _, group in groupby(sorted(paths), key=lambda t: t[0])
                for item in islice(group, 2)]

    paths = trace(m, n)
    trace.cache_clear()
    paired = old.count("=") + old.count("X")
    # Show a distinct witness if the original is already optimal. Never
    # interpret such a tie as an acceptable repair, even if it has fewer X.
    _, _, new = min(paths, key=lambda t: (t[2] == old, t[0] < paired, t[1], -t[0], t[2]))
    if score(new) != h[m][n] or score(old) > h[m][n]:
        raise ValueError("inconsistent global score or traceback")
    return new, len(paths) > 1


def coordinates(ref, qry, path, q0, strand, length):
    """Replay on oriented slices; return raw query coordinate per ref base."""
    r = q = 0
    mapped = []
    for op in path:
        if op in "=X" and (ref[r] == qry[q]) != (op == "="):
            raise ValueError("invalid diagonal in window")
        if op != "I":
            raw = q0 + q if strand == "+" else length - 1 - q0 - q
            mapped.append(None if op == "D" else raw)
            r += 1
        q += op != "D"
    if (r, q) != (len(ref), len(qry)):
        raise ValueError("window endpoint mismatch")
    return mapped


def repeated(seq):
    """Canonical anchor copies in either orientation, including across origin."""
    circular = seq + seq[: ANCHOR - 1]
    comp = str.maketrans("ACGT", "TGCA")
    seen, copies = set(), set()
    for i in range(len(seq)):
        word = circular[i : i + ANCHOR]
        rc = word.translate(comp)[::-1]
        if word in seen or rc in seen or word == rc:
            copies.update((word, rc))
        seen.add(word)
    return copies


def windows(path, ref, qry, r0, q0, ambiguous, copies, skipped):
    """One PAF block only; never stitch bg groups or wrap either axis."""
    start = used = 0
    r, q = r0, q0
    for anchor in re.finditer(f"={{{ANCHOR},}}|\\Z", path):
        stop = anchor.start()
        core = path[start:stop]
        dr, dq = len(core) - core.count("I"), len(core) - core.count("D")
        if "I" in core or "D" in core:
            left, right = start - ANCHOR, stop + ANCHOR
            a, b = r - ANCHOR, q - ANCHOR
            end_r, end_q = r + dr + ANCHOR, q + dq + ANCHOR
            if ambiguous:
                skipped["ambiguous"] += 1
            elif left < 0 or right > len(path):
                origin = (left < 0 and (r == 0 or q == 0)) or (
                    right > len(path) and (r + dr == len(ref) or q + dq == len(qry))
                )
                skipped["origin" if origin else "block_edge"] += 1
            elif max(end_r - a, end_q - b) > LIMIT:
                skipped["over_budget"] += 1
            elif left < used:
                skipped["overlap"] += 1
            else:
                x, y = ref[a:end_r], qry[b:end_q]
                if re.search("[^ACGT]", x) or re.search("[^ACGT]", y):
                    skipped["non_acgt"] += 1
                elif any(x[:ANCHOR] in c or x[-ANCHOR:] in c for c in copies):
                    skipped["repeat"] += 1
                else:
                    used = right
                    yield left, a, b, x, y, path[left:right]
        start = anchor.end()
        r += dr + start - stop
        q += dq + start - stop


def indexed(path, tags):
    result = {}
    for row in records(path):
        tag = row["id"]
        if tag in tags:
            if tag in result:
                raise ValueError(f"duplicate {tag} in {path}")
            result[tag] = row
    if tags - result.keys():
        raise ValueError(f"missing tasks in {path}: {sorted(tags - result.keys())}")
    return result


def archive(root, tree):
    if not re.fullmatch(r"s2100[123]_h0\.(02|05|1)", tree):
        raise ValueError("expected a development tree (21001-21003)")
    folder = root / tree
    raw = folder / "raw.fa"
    seqs, sha = read(raw), digest(raw)
    choice = select_reference(seqs, reference="auto", circular=True)
    ref = choice.reference
    rows = [row for row in records(root / "choices.tsv")
            if row["tree"] == tree and row["strategy"] == "auto15"]
    if (not ref or len(rows) != len(seqs) or {r["id"] for r in rows} != seqs.keys()
            or any(r["input_sha256"] != sha or r["ref"] != ref
                   or r["selected"] != str(int(r["id"] == ref))
                   or int(r["rank"]) != choice.ranks[r["id"]] for r in rows)):
        raise ValueError(f"{tree}: automatic choice or raw input mismatch")
    tags = {f"{tree}.raw.{ref}.{q}": q for q in sorted(seqs) if q != ref}
    runs = indexed(root / "runs.tsv", tags.keys())
    manifest = indexed(root / "manifest.tsv", tags.keys())
    config = json.loads((root / "config.json").read_text())["args"]
    logs = {}
    if config.get("star_only"):
        for row in records(root / "tasks.tsv"):
            tag = row["id"]
            if tag not in tags or row["strategy"] != "auto15":
                continue
            if tag in logs or not re.fullmatch("[0-9a-f]{64}", row["key"]) or row["attempt"] not in ("1", "2"):
                raise ValueError(f"{tag}: invalid automatic task")
            logs[tag] = root / "tasks" / row["key"] / row["attempt"] / "logs"
        if logs.keys() != tags.keys():
            raise ValueError(f"{tree}: missing automatic tasks")
    paths = {name: folder / f"raw.{name}.fa" for name in seqs}
    hashes = {}
    for name, path in paths.items():
        if read(path) != {name: seqs[name]}:
            raise ValueError(f"{path}: not the raw record")
        hashes[name] = digest(path)
    for tag, q in tags.items():
        row = runs[tag]
        paf, msa = (logs.get(tag, root / "logs") / f"{tag}.{suffix}" for suffix in ("out", "msa"))
        cmd = json.loads(manifest[tag]["command"])
        inputs = json.loads(manifest[tag]["inputs_sha256"])
        expected = list(map(str, pair_command(config["wga"], paths[ref], paths[q], True, config["threads"], (), msa)))
        if cmd != expected or inputs != {str(paths[k]): hashes[k] for k in (ref, q)}:
            raise ValueError(f"{tag}: unexpected command, direction or input digest")
        if row["status"] not in ("ok", "no_hits") or row["replayFail"] != "0":
            raise ValueError(f"{tag}: failed task or replay")
        Run.validate_pair(paf, msa, paths[ref], paths[q], tag, True)
        lines = [line for line in paf.read_text().splitlines() if line and not line.startswith("#")]
        if len(lines) != int(row["blocks"]) or bool(lines) != (row["status"] == "ok"):
            raise ValueError(f"{tag}: block count mismatch")
        yield tag, ref, q, seqs[ref], seqs[q], lines, sha, digest(paf), digest(msa)


def block(line):
    f = line.split("\t")
    tags = {t[:5]: t[5:] for t in f[12:]}
    cg = tags["cg:Z:"]
    if tags["tp:A:"] != "P" or "M" in cg:
        raise ValueError("expected primary =XID CIGAR")
    path = "".join(op * int(n) for n, op in re.findall(r"(\d+)([=XID])", cg))
    if score(path) != int(tags["AS:i:"]):
        raise ValueError("PAF score differs from default two-piece scoring")
    q0 = int(f[2]) if f[4] == "+" else int(f[1]) - int(f[3])
    return path, int(f[7]), q0, f[4], f[11] == "0" or tags.get("am:i:") == "1"


def decision(n, ties, improvements):
    if n < TARGET:
        return "insufficient"
    return "stop" if 100 * ties > 99 * n and not improvements else "review"


def probe(root, tree, out):
    root = root.resolve()
    if out.resolve().is_relative_to(root):
        raise ValueError("use a new directory outside the archive")
    out.mkdir(parents=True, exist_ok=False)
    n = ties = alternate = reduced = 0
    ref_copies = None
    for tag, ref, q, rs, qs, lines, sha, paf_sha, msa_sha in archive(root, tree):
        before = n
        skipped = Counter()
        if ref_copies is None:
            ref_copies = repeated(rs)
        if n < TARGET:
            copies = ref_copies, repeated(qs)
        for index, line in enumerate(lines, 1):
            path, r0, q0, strand, ambiguous = block(line)
            if n == TARGET:
                continue
            oriented = qs if strand == "+" else reverse_complement(qs)
            for col, r, b, x, y, old in windows(path, rs, oriented, r0, q0, ambiguous, copies, skipped):
                new, multiple = optimal(x, y, old)
                a, z = (b, b + len(y)) if strand == "+" else (len(qs) - b - len(y), len(qs) - b)
                maps = [coordinates(x, y, s, b, strand, len(qs)) for s in (old, new)]
                changes = [[r + i, u, v] for i, (u, v) in enumerate(zip(*maps)) if u != v]
                p, t = (len(x) - s.count("D") for s in (old, new))
                added = sum(u is None for _, u, _ in changes)
                lost = sum(v is None for _, _, v in changes)
                old_score, new_score = score(old), score(new)
                delta = new_score - old_score
                improves = delta > 0 and t >= p and new.count("X") < old.count("X")
                n += 1
                ties += delta == 0
                alternate += delta == 0 and new != old
                reduced += improves
                table(out / "windows.tsv",
                      "sample id block col strand r0 r1 q0 q1 q_oriented0 q_oriented1 "
                      "old_cigar new_cigar old_score new_score delta multiple_optima old_X new_X "
                      "old_paired new_paired added lost replaced strict_reduced_X_no_column_loss "
                      "changes_ref_oldq_newq",
                      [n, tag, index, col, strand, r, r + len(x), a, z, b, b + len(y),
                       cigar(old), cigar(new), old_score, new_score, delta, int(multiple),
                       old.count("X"), new.count("X"), p, t, added, lost, len(changes) - added - lost,
                       int(improves), json.dumps(changes)])
                if n == TARGET:
                    break
        table(out / "tasks.tsv",
              "id raw_sha256 paf_sha256 msa_sha256 blocks sampled candidates cutoff " + " ".join(SKIPS),
              [tag, sha, paf_sha, msa_sha, len(lines), n - before, n - before + sum(skipped.values()),
               int(n == TARGET), *(skipped[k] for k in SKIPS)])
    result = decision(n, ties, reduced)
    table(out / "summary.tsv",
          "tree ref anchor max_axis target sampled old_optimal equal_alternative strict "
          "strict_reduced_X_no_column_loss decision",
          [tree, ref, ANCHOR, LIMIT, TARGET, n, ties, alternate, n - ties, reduced, result])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--tree", default="s21001_h0.1")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    print(probe(args.archive, args.tree, args.out), args.out / "summary.tsv")
