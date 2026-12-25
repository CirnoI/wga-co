import csv
import json
import tempfile
import unittest
from pathlib import Path
from random import Random

import numpy as np
from Bio.Seq import reverse_complement

import bench_suite as suite
from wga_star import build_star, canonical_kmers, load_records, main, select_reference


WGA = Path(__file__).resolve().with_name("wga3")


def related_records():
    base = "".join(Random(42).choices("ACGT", k=2048))
    mutated = base[:323] + ("A" if base[323] != "A" else "T") + base[324:]
    deleted = base[:1300] + base[1307:]
    return {"a|left": mutated, "mid.2": base, "z:right": deleted}


class CanonicalKmerTests(unittest.TestCase):
    def test_circular_kmers_are_rotation_and_reverse_complement_invariant(self):
        seq = "ACGTTGCAACCTGATCGATCGGATCCGTA"
        expected_count, expected = canonical_kmers(seq, k=7, circular=True)
        rotated_count, rotated = canonical_kmers(seq[9:] + seq[:9], k=7, circular=True)
        rc_count, rc = canonical_kmers(str(reverse_complement(seq)), k=7, circular=True)
        self.assertEqual((expected_count, len(expected)), (len(seq), len(expected)))
        self.assertEqual(rotated_count, expected_count)
        self.assertEqual(rc_count, expected_count)
        np.testing.assert_array_equal(rotated, expected)
        np.testing.assert_array_equal(rc, expected)

    def test_linear_windows_keep_end_boundaries_and_skip_ambiguous_windows(self):
        seq = "A" * 15 + "N" + "C" * 15
        valid, kmers = canonical_kmers(seq, k=15, circular=False)
        self.assertEqual(valid, 2)
        self.assertEqual(len(kmers), 2)
        self.assertEqual(canonical_kmers("A" * 14, k=15, circular=False)[0], 0)
        self.assertEqual(canonical_kmers("A" * 14, k=15, circular=True)[0], 0)
        self.assertGreater(canonical_kmers(seq, k=15, circular=True)[0], valid)

        other = "ACGTTGCAACCTGATCGATCGGATCCGTA"
        shifted = other[9:] + other[:9]
        _, linear = canonical_kmers(other, k=7, circular=False)
        _, linear_shifted = canonical_kmers(shifted, k=7, circular=False)
        self.assertFalse(np.array_equal(linear, linear_shifted))

    def test_kmer_size_is_bounded_by_encoding(self):
        with self.assertRaises(ValueError):
            canonical_kmers("ACGT", k=33)


class ReferenceSelectionTests(unittest.TestCase):
    def test_identical_records_tie_by_stable_id(self):
        seq = "ACGTACGTGCAATGCTAGCTACGATCGT"
        result = select_reference({"zeta": seq, "alpha": seq, "mu": seq})
        self.assertEqual(result.reference, "alpha")
        self.assertEqual(result.ranks, {"alpha": 1, "mu": 2, "zeta": 3})
        self.assertTrue(all(score == 0 for score in result.scores.values()))

    def test_zero_intersection_requires_explicit_reference_in_auto_mode(self):
        records = {"a": "A" * 32, "b": "C" * 32}
        automatic = select_reference(records, reference="auto")
        self.assertIsNone(automatic.reference)
        self.assertEqual(automatic.zero_overlap_pairs, (("a", "b"),))
        self.assertTrue(all(np.isinf(score) for score in automatic.scores.values()))
        explicit = select_reference(records, reference="b")
        self.assertEqual(explicit.reference, "b")

    def test_empty_kmer_sets_are_reported_and_explicit_reference_is_allowed(self):
        result = select_reference({"ambiguous": "N" * 40, "valid": "A" * 40})
        self.assertIsNone(result.reference)
        self.assertEqual(result.empty_records, ("ambiguous",))
        self.assertEqual(
            select_reference(
                {"ambiguous": "N" * 40, "valid": "A" * 40}, reference="ambiguous"
            ).reference,
            "ambiguous",
        )

    def test_reference_validation_rejects_missing_id_and_single_record(self):
        with self.assertRaisesRegex(ValueError, "reference ID not found"):
            select_reference(
                {"present": "A" * 20, "other": "A" * 20}, reference="absent"
            )
        with self.assertRaisesRegex(ValueError, "at least two"):
            select_reference({"only": "A" * 20})

    def test_fifteen_mer_selection_is_invariant_to_circular_transforms(self):
        records = related_records()
        original = select_reference(records)
        self.assertEqual(original.reference, "mid.2")
        self.assertTrue(all(0 < score < np.inf for score in original.scores.values()))
        self.assertEqual(len(set(original.scores.values())), len(records))
        names = list(records)
        Random(19).shuffle(names)
        for target in [*names, None]:
            for mode in ("identity", "rotate", "rc", "both"):
                with self.subTest(target=target, mode=mode):
                    transformed = {}
                    for index, name in enumerate(names):
                        seq = records[name]
                        if target is None or target == name:
                            if mode in ("rotate", "both"):
                                shift = 317 + index * 23
                                seq = seq[shift:] + seq[:shift]
                            if mode in ("rc", "both"):
                                seq = reverse_complement(seq)
                        transformed[name] = seq
                    selection = select_reference(transformed, circular=True)
                    self.assertEqual(selection.reference, original.reference)
                    self.assertEqual(selection.unique_kmers, original.unique_kmers)
                    self.assertEqual(selection.scores, original.scores)
                    self.assertEqual(selection.ranks, original.ranks)

    def test_auto_selection_uses_smallest_finite_sum(self):
        rng = Random(7)
        base = "".join(rng.choices("ACGT", k=120))
        near = list(base)
        near[50] = "A" if near[50] != "A" else "C"
        distant = list(base)
        for index in (5, 25, 45, 65, 85, 105):
            distant[index] = "A" if distant[index] != "A" else "C"
        result = select_reference(
            {"a": base, "b": "".join(near), "c": "".join(distant)}
        )
        finite = [name for name, score in result.scores.items() if np.isfinite(score)]
        self.assertTrue(finite)
        self.assertEqual(result.reference, "a")
        self.assertEqual(
            result.reference,
            min(finite, key=lambda name: (result.scores[name], name)),
        )

    def test_loader_rejects_duplicate_ids_and_empty_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "duplicate.fa"
            path.write_text(">same first\nACGTACGTACGTACG\n>same second\nTTTTTTTTTTTTTTT\n")
            with self.assertRaisesRegex(ValueError, "duplicate record IDs"):
                load_records(path)
            path.write_text("")
            with self.assertRaisesRegex(ValueError, "no records"):
                load_records(path)


def read_table(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


@unittest.skipUnless(WGA.is_file(), "build ./wga3 to run star integration tests")
class StarIntegrationTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.input = self.root / "records.fa"

    def test_real_star_direction_replay_and_thread_independence(self):
        records = related_records()
        seq = records["z:right"]
        records["z:right"] = reverse_complement(seq[481:] + seq[:481])
        self.input.write_text("".join(
            f">{name} original description\n{seq.lower()}\n" for name, seq in records.items()
        ))
        for mode, ref in [("auto", "mid.2"), ("a|left", "a|left")]:
            baseline = None
            for threads in (1, 4):
                with self.subTest(mode=mode, threads=threads):
                    out = self.root / f"{ref}-{threads}"
                    main(["--input", str(self.input), "--reference", mode, "--circular",
                          "--wga", str(WGA), "--threads", str(threads), "--out", str(out)])
                    chosen = [row["id"] for row in read_table(out / "choices.tsv")
                              if row["selected"] == "1"]
                    self.assertEqual(chosen, [ref])
                    star = suite.read(out / "star.fa")
                    self.assertEqual(set(star), set(records))
                    self.assertEqual(star[ref], records[ref])
                    projections = read_table(out / "projections.tsv")
                    self.assertCountEqual([row["query"] for row in projections], set(records) - {ref})
                    runs = {row["id"]: row for row in read_table(out / "runs.tsv")}
                    commands = {row["id"]: json.loads(row["command"])
                                for row in read_table(out / "manifest.tsv")}
                    pafs = {}
                    for row in projections:
                        query = row["query"]
                        paf, msa = out / row["paf"], out / row["projection"]
                        tag = paf.stem
                        cmd = commands[tag]
                        self.assertEqual(cmd[cmd.index("-t") + 1], str(threads))
                        r, q = map(Path, cmd[-2:])
                        self.assertEqual(suite.read(r), {ref: records[ref]})
                        self.assertEqual(suite.read(q), {query: records[query]})
                        parsed, rows = suite.Run.validate_pair(paf, msa, r, q, tag, True)
                        self.assertEqual(rows, {ref: star[query]})
                        self.assertEqual(len(star[query]), len(records[ref]))
                        self.assertEqual(row["status"], "ok")
                        self.assertEqual(row["blocks"], runs[tag]["blocks"])
                        self.assertEqual(int(row["blocks"]), parsed["n_prim"])
                        self.assertGreater(len(parsed["aligned"]), 1800)
                        pafs[query] = paf.read_text()
                        lines = pafs[query].splitlines()
                        self.assertEqual(len(lines), parsed["n_prim"])
                        for line in lines:
                            fields = line.split("\t")
                            self.assertEqual((fields[5], fields[0]), (ref, query))
                            self.assertEqual(fields[4], "-" if query == "z:right" else "+")
                    if baseline is None:
                        baseline = star, pafs
                    else:
                        self.assertEqual((star, pafs), baseline)

    def test_no_hits_retained_but_engine_failures_are_not_projections(self):
        records = {"good": related_records()["mid.2"], "empty": "N" * 200}
        records["copy"] = records["good"]
        suite.fasta(self.input, records)
        out = self.root / "no_hits"
        _, star = build_star(self.input, out, WGA, reference="good", threads=1)
        self.assertEqual(suite.read(star)["empty"], "-" * len(records["good"]))
        rows = read_table(out / "projections.tsv")
        self.assertCountEqual([row["query"] for row in rows], ["copy", "empty"])
        empty = next(row for row in rows if row["query"] == "empty")
        self.assertEqual((empty["status"], empty["blocks"]), ("no_hits", "0"))
        self.assertEqual((out / empty["paf"]).read_text(), "")

        out = self.root / "failure"
        with self.assertRaisesRegex(RuntimeError, "0/2 queries succeeded"):
            build_star(self.input, out, WGA, reference="empty", threads=1)
        self.assertFalse((out / "star.fa").exists())
        rows = read_table(out / "projections.tsv")
        self.assertCountEqual([row["query"] for row in rows], ["copy", "good"])
        errors = {row["id"]: row["reason"] for row in read_table(out / "errors.tsv")}
        for row in rows:
            self.assertEqual((row["status"], row["blocks"]), ("failed", "NA"))
            self.assertEqual(errors[Path(row["paf"]).stem], row["reason"])
            self.assertIn("exit_", row["reason"])


if __name__ == "__main__":
    unittest.main()
