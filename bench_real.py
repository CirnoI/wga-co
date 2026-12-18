"""Versioned Solanaceae panel and independent annotation checks."""

import argparse
import hashlib
import json
import subprocess
import time
from collections import defaultdict
from datetime import UTC, datetime
from pathlib import Path

from Bio import SeqIO

ACCESSIONS = [
    "NC_001879.2",
    "NC_007500.1",
    "NC_007602.1",
    "NC_007898.1",
    "NC_008096.2",
    "NC_018552.1",
    "NC_018117.1",
]


def fetch(folder):
    folder.mkdir(parents=True, exist_ok=True)
    manifest = folder / "inputs.json"
    frozen = json.loads(manifest.read_text()) if manifest.exists() else {}
    rows = {}
    for acc in ACCESSIONS:
        seq = None
        for suffix, fmt, kind in [("fa", "fasta", "fasta"), ("gb", "genbank", "gb")]:
            path = folder / f"{acc}.{suffix}"
            url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype={kind}&retmode=text"
            tmp = path.with_suffix(".part")
            if not path.exists():
                time.sleep(0.5)
                subprocess.run(
                    [
                        "curl",
                        "-fsSL",
                        "--max-time",
                        "45",
                        "--retry",
                        "3",
                        url,
                        "-o",
                        tmp,
                    ],
                    check=True,
                )
            src = path if path.exists() else tmp
            rec = SeqIO.read(src, fmt)
            if rec.id != acc or (seq is not None and rec.seq != seq):
                raise ValueError(f"inconsistent record {path}")
            seq = rec.seq
            digest = hashlib.sha256(src.read_bytes()).hexdigest()
            if path.name in frozen and frozen[path.name]["sha256"] != digest:
                raise ValueError(f"frozen input changed: {path}")
            if src == tmp:
                tmp.replace(path)
            rows[path.name] = {
                "sha256": digest,
                "url": url,
                "length": len(seq),
                "date": datetime.fromtimestamp(path.stat().st_mtime, UTC).isoformat(),
            }
        print(acc, len(seq), flush=True)
    manifest.write_text(json.dumps(rows, indent=2))


def genes(record):
    groups = defaultdict(list)
    for f in record.features:
        if (
            f.type in ("CDS", "tRNA", "rRNA")
            and f.location
            and f.location.strand
            and "gene" in f.qualifiers
        ) and not any(p.ref for p in f.location.parts):
            groups[f.type, f.qualifiers["gene"][0]].append(
                (f.location.strand, list(f.location))
            )
    return groups


def annotations(ref, qry, mapping):
    for key in sorted(ref.keys() | qry.keys()):
        a, b = ref.get(key, []), qry.get(key, [])
        if len(a) != 1 or len(b) != 1:
            yield (
                *key,
                "missing" if not a or not b else "multiple",
                0,
                0,
                0,
                None,
                None,
            )
            continue
        (s, x), (t, y) = a[0], b[0]
        target = set(y)
        strand = "+" if s == t else "-"
        hits = [mapping.get(i, (None, None)) for i in x]
        ok = sum(j in target and st == strand for j, st in hits)
        wrong = sum(j in target and st != strand for j, st in hits)
        offsets = [
            abs(j - end) if j is not None else None
            for (j, _), end in zip((hits[0], hits[-1]), (y[0], y[-1]))
        ]
        yield (*key, "unique", len(x), ok, wrong, *offsets)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    fetch(parser.parse_args().folder)
