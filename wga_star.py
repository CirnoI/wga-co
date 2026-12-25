"""Select a reference and build a reference-projected FASTA from multi-FASTA."""

import argparse
import csv
import math
import os
import time
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import bench_suite as suite

ROOT = Path(__file__).resolve().parent
KMER_SIZE = 15
_BASE_CODES = np.full(256, 255, dtype=np.uint8)
for _base, _code in zip(b"ACGT", range(4)):
    _BASE_CODES[_base] = _code


@dataclass(frozen=True)
class Selection:
    """Reference-selection metrics, including records that cannot be ranked."""

    reference: str | None
    valid_windows: dict[str, int]
    unique_kmers: dict[str, int]
    scores: dict[str, float]
    ranks: dict[str, int]
    kmer_seconds: dict[str, float]
    elapsed_seconds: float
    empty_records: tuple[str, ...]
    zero_overlap_pairs: tuple[tuple[str, str], ...]


def canonical_kmers(sequence, k=KMER_SIZE, circular=True):
    """Return (valid-window count, sorted unique canonical DNA k-mer codes).

    Canonical codes are the smaller of the forward and reverse-complement
    two-bit encodings. Ambiguous bases invalidate every window containing them.
    Circular windows wrap at the sequence boundary; linear windows do not.
    Sequences shorter than k contribute no windows in either mode.
    """
    if not 1 <= k <= 32:
        raise ValueError("k must be between 1 and 32")
    sequence = str(sequence).upper()
    length = len(sequence)
    if length < k:
        return 0, np.empty(0, dtype=np.uint64)

    window_count = length if circular else length - k + 1
    codes = _BASE_CODES[np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)]
    if circular:
        codes = np.concatenate((codes, codes[: k - 1]))

    valid = np.ones(window_count, dtype=bool)
    forward = np.zeros(window_count, dtype=np.uint64)
    reverse = np.zeros(window_count, dtype=np.uint64)
    for offset in range(k):
        chunk = codes[offset : offset + window_count].astype(np.uint64, copy=False)
        valid &= chunk < 4
        safe = np.minimum(chunk, 3)
        forward = (forward << 2) | safe
        reverse |= (3 - safe) << (2 * offset)

    valid_count = int(valid.sum())
    canonical = np.minimum(forward, reverse)
    return valid_count, np.unique(canonical[valid])


def select_reference(records, reference="auto", circular=True):
    """Select the finite minimum-sum canonical 15-mer distance medoid.

    The explicit-reference mode still returns the same ranking diagnostics, but
    does not require all pairwise distances to be finite. If auto mode has no
    finite candidate, ``Selection.reference`` is ``None`` and the problematic
    records/pairs remain available for a diagnostic report.
    """
    if len(records) < 2:
        raise ValueError("at least two FASTA records are required")
    if any(not name for name in records):
        raise ValueError("FASTA record IDs must not be empty")
    if reference != "auto" and reference not in records:
        raise ValueError(f"reference ID not found: {reference!r}")

    started = time.perf_counter()
    names = sorted(records)
    kmers = {}
    valid_windows = {}
    kmer_seconds = {}
    for name in names:
        one_started = time.perf_counter()
        valid_windows[name], kmers[name] = canonical_kmers(
            records[name], circular=circular
        )
        kmer_seconds[name] = time.perf_counter() - one_started

    scores_parts = {name: [] for name in names}
    zero_overlap_pairs = []
    for index, first in enumerate(names):
        a = kmers[first]
        for second in names[index + 1 :]:
            b = kmers[second]
            if not len(a) or not len(b):
                distance = math.inf
                zero_overlap_pairs.append((first, second))
            else:
                shared = int(np.intersect1d(a, b, assume_unique=True).size)
                if shared == 0:
                    distance = math.inf
                    zero_overlap_pairs.append((first, second))
                else:
                    ratio = 2 * shared / (len(a) + len(b))
                    distance = -math.log(ratio) / KMER_SIZE
            scores_parts[first].append(distance)
            scores_parts[second].append(distance)

    scores = {
        name: (
            math.inf
            if any(math.isinf(value) for value in values)
            else math.fsum(values)
        )
        for name, values in scores_parts.items()
    }
    ordered = sorted(
        names,
        key=lambda name: (
            not math.isfinite(scores[name]),
            scores[name] if math.isfinite(scores[name]) else math.inf,
            name,
        ),
    )
    ranks = {name: rank for rank, name in enumerate(ordered, 1)}
    if reference == "auto":
        finite = [name for name in names if math.isfinite(scores[name])]
        chosen = min(finite, key=lambda name: (scores[name], name)) if finite else None
    else:
        chosen = reference

    return Selection(
        reference=chosen,
        valid_windows=valid_windows,
        unique_kmers={name: len(kmers[name]) for name in names},
        scores=scores,
        ranks=ranks,
        kmer_seconds=kmer_seconds,
        elapsed_seconds=time.perf_counter() - started,
        empty_records=tuple(name for name in names if not len(kmers[name])),
        zero_overlap_pairs=tuple(zero_overlap_pairs),
    )


def load_records(path):
    """Read FASTA with bench_suite's normalized IDs and uppercase sequences."""
    try:
        records = suite.read(Path(path))
    except (ValueError, OSError, UnicodeError) as exc:
        raise ValueError(
            f"cannot read FASTA (check syntax and duplicate record IDs): {exc}"
        ) from exc
    if not records:
        raise ValueError("FASTA contains no records")
    if any(not sequence for sequence in records.values()):
        empty = sorted(name for name, sequence in records.items() if not sequence)
        raise ValueError(f"FASTA contains empty sequences: {', '.join(empty)}")
    if len(records) < 2:
        raise ValueError("at least two FASTA records are required")
    return records


def _save_selection(run, selection, mode, input_sha256):
    reference = selection.reference
    for name in sorted(selection.scores, key=lambda item: selection.ranks[item]):
        if reference is None:
            reason = "no_finite_auto_candidate"
        elif name == reference:
            reason = "minimum_total_distance" if mode == "auto" else "explicit_reference"
        else:
            reason = "ranked_by_total_distance"
        suite.table(
            run.out / "choices.tsv",
            "id valid_windows unique_kmers score rank selected reason kmer_seconds selection_seconds input_sha256",
            [
                name,
                selection.valid_windows[name],
                selection.unique_kmers[name],
                selection.scores[name],
                selection.ranks[name],
                int(name == reference),
                reason,
                selection.kmer_seconds[name],
                selection.elapsed_seconds,
                input_sha256,
            ],
        )
    for name in selection.empty_records:
        suite.table(
            run.out / "selection_diagnostics.tsv",
            "kind record_a record_b detail",
            ["empty_kmer_set", name, "NA", "no valid canonical 15-mer windows"],
        )
    for first, second in selection.zero_overlap_pairs:
        suite.table(
            run.out / "selection_diagnostics.tsv",
            "kind record_a record_b detail",
            ["zero_intersection", first, second, "pairwise distance is infinite"],
        )


def _project_query(run, tag, ref_path, query_path, ref_name, circular):
    result = run.pair(tag, ref_path, query_path, circular=circular, project=True)
    if result is None:
        return None
    parsed, rows = result
    # Run.validate_pair replayed the primary blocks and checked the entire row.
    # A circular split can emit an indel-only block with no aligned base pairs.
    return parsed["n_prim"], rows[ref_name]


def _by_tag(path):
    if not path.exists():
        return {}
    with path.open(newline="") as stream:
        return {row["id"]: row for row in csv.DictReader(stream, delimiter="\t")}


def build_star(
    input_path,
    out,
    wga,
    reference="auto",
    circular=True,
    threads=4,
    timeout=600,
):
    """Run selected-reference pairwise alignments and create a star FASTA."""
    records = load_records(input_path)
    selection = select_reference(records, reference=reference, circular=circular)
    input_path = Path(input_path).resolve()
    out = Path(out).resolve()
    wga = Path(wga).resolve()
    input_digest = suite.digest(input_path)
    args = SimpleNamespace(
        input=input_path,
        reference=reference,
        circular=circular,
        out=out,
        wga=wga,
        cp=None,
        threads=threads,
        jobs=1,
        timeout=timeout,
    )
    run = suite.Run(args)
    _save_selection(run, selection, reference, input_digest)
    if selection.reference is None:
        details = []
        if selection.empty_records:
            details.append("empty k-mer sets: " + ", ".join(selection.empty_records))
        if selection.zero_overlap_pairs:
            details.append(
                "zero-overlap pairs: "
                + ", ".join(f"{a}/{b}" for a, b in selection.zero_overlap_pairs)
            )
        raise ValueError(
            "automatic reference selection has no finite candidate; "
            + "; ".join(details)
            + "; specify --reference ID"
        )

    ref_name = selection.reference
    input_dir = run.out / "inputs"
    input_dir.mkdir()
    ref_path = suite.fasta(input_dir / "reference.fa", {ref_name: records[ref_name]})
    projections = {ref_name: records[ref_name]}
    queries = {}
    for index, query_name in enumerate(sorted(set(records) - {ref_name}), 1):
        tag = f"pair_{index:04d}"
        result = None
        try:
            query_path = suite.fasta(
                input_dir / f"{tag}.fa", {query_name: records[query_name]}
            )
            result = _project_query(run, tag, ref_path, query_path, ref_name, circular)
        except (OSError, ValueError, KeyError, IndexError, AssertionError) as exc:
            suite.table(run.out / "errors.tsv", "id reason", [tag, str(exc)])
        queries[tag] = query_name, result

    runs = _by_tag(run.out / "runs.tsv")
    errors = _by_tag(run.out / "errors.tsv")
    for tag, (query_name, result) in queries.items():
        telemetry = runs.get(tag, {})
        status, blocks = "failed", None
        if result is None:
            if tag in errors:
                reason = errors[tag]["reason"]
            else:
                reason = f'{telemetry["status"]}; see logs/{tag}.err'
                suite.table(run.out / "errors.tsv", "id reason", [tag, reason])
        else:
            # The star command never requests secondary output. Every emitted
            # block must therefore have been accounted for by strict replay.
            count, projected = result
            expected = "ok" if count else "no_hits"
            if telemetry["blocks"] != str(count) or telemetry["status"] != expected:
                reason = f"engine telemetry disagrees with {count} replayed primary blocks"
                suite.table(run.out / "errors.tsv", "id reason", [tag, reason])
            else:
                projections[query_name] = projected
                blocks, status = count, expected
                reason = "NA" if count else "valid alignment with no primary blocks"
        suite.table(
            run.out / "projections.tsv",
            "query status blocks paf projection reason",
            [query_name, status, blocks, f"logs/{tag}.out", f"logs/{tag}.msa", reason],
        )

    expected_queries = len(records) - 1
    if len(projections) == len(records):
        suite.fasta(run.out / "star.fa", projections)
    else:
        if len(projections) > 1:
            suite.fasta(run.out / "star.partial.fa", projections)
        raise RuntimeError(
            f"incomplete star projection: {len(projections) - 1}/{expected_queries} "
            "queries succeeded; see runs.tsv, errors.tsv, and logs/"
        )
    return selection, run.out / "star.fa"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="multi-record FASTA")
    parser.add_argument(
        "--reference",
        default="auto",
        help="reference FASTA ID, or 'auto' for the canonical 15-mer medoid",
    )
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    parser.add_argument("--wga", type=Path, default=ROOT / "wga3")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--timeout", type=int, default=600)
    topology = parser.add_mutually_exclusive_group()
    topology.add_argument(
        "--circular", dest="circular", action="store_true", help="wrap sequence ends"
    )
    topology.add_argument(
        "--linear",
        dest="circular",
        action="store_false",
        help="keep sequence ends as boundaries",
    )
    parser.set_defaults(circular=True)
    args = parser.parse_args(argv)
    if args.threads < 1 or args.timeout < 1:
        parser.error("--threads and --timeout must be positive")
    args.input = args.input.resolve()
    args.out = args.out.resolve()
    args.wga = args.wga.resolve()
    if not args.input.is_file():
        parser.error(f"input FASTA not found: {args.input}")
    if not args.wga.is_file() or not os.access(args.wga, os.X_OK):
        parser.error(f"WGA binary is missing or not executable: {args.wga}")
    if args.out.exists():
        parser.error(f"refusing to overwrite existing output directory: {args.out}")
    try:
        selection, star = build_star(
            args.input,
            args.out,
            args.wga,
            reference=args.reference,
            circular=args.circular,
            threads=args.threads,
            timeout=args.timeout,
        )
    except (ValueError, OSError) as exc:
        parser.exit(2, f"error: {exc}\n")
    except RuntimeError as exc:
        parser.exit(1, f"error: {exc}\n")
    print(f"Reference: {selection.reference}")
    print(f"Star FASTA: {star}")
    print(f"Choices and per-query results: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
