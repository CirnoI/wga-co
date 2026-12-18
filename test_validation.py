"""Unit tests for paired tree inference and frozen validation controls."""

import csv
import json
import tempfile
import unittest
from pathlib import Path

import bench_validation as validation


class PairedBootstrapTests(unittest.TestCase):
    def test_run_id_parser_keeps_decimal_height_out_of_task_class(self):
        run_id = "s21001_h0.02.raw.sp00.sp01"
        self.assertEqual(validation.tree_label(run_id), "s21001_h0.02")
        self.assertEqual(validation.tree_task_class(run_id), "raw")

    def test_bootstrap_pairs_by_tree_and_is_reproducible(self):
        a = {"a": 1.0, "b": 4.0, "c": 10.0, "d": 12.0}
        b = {"a": 0.0, "b": 2.0, "c": 5.0, "d": 8.0}
        strata = {"a": "low", "b": "low", "c": "high", "d": "high"}
        first = validation.stratified_paired_bootstrap(a, b, strata, 1000, 17)
        second = validation.stratified_paired_bootstrap(a, b, strata, 1000, 17)
        self.assertEqual(first, second)
        self.assertEqual(first["paired_trees"], 4)
        self.assertEqual(first["strata"], 2)
        self.assertAlmostEqual(first["mean_difference"], 3.0)
        self.assertLessEqual(first["ci95_low"], 3.0)
        self.assertGreaterEqual(first["ci95_high"], 3.0)

    def test_bootstrap_rejects_single_tree_stratum(self):
        with self.assertRaisesRegex(ValueError, "each stratum"):
            validation.stratified_paired_bootstrap(
                {"a": 1, "b": 2}, {"a": 0, "b": 0}, {"a": "only", "b": "other"}
            )

    def test_effect_table_pairs_methods_within_baseline(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "effects.tsv"
            with source.open("w", newline="") as stream:
                writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
                writer.writerow(["tree", "method", "baseline", "pairs", "bias", "mae"])
                for tree, a, b in [
                    ("s1_h0.02", 0.01, 0.03),
                    ("s2_h0.02", 0.02, 0.05),
                    ("s3_h0.10", 0.04, 0.09),
                    ("s4_h0.10", 0.05, 0.12),
                ]:
                    writer.writerow([tree, "A", "T", 190, a, a])
                    writer.writerow([tree, "B", "T", 190, b, b])
            rows = validation.paired_effect_rows(source, replicates=100, seed=10)
            self.assertEqual(len(rows), 2)  # bias and MAE, each paired by tree
            self.assertTrue(all(row["paired_trees"] == 4 for row in rows))
            self.assertTrue(all(row["method_a"] == "A" for row in rows))
            self.assertTrue(all(row["mean_difference"] < 0 for row in rows))


class FreezeTests(unittest.TestCase):
    def test_freeze_check_and_dry_run(self):
        with tempfile.TemporaryDirectory() as directory:
            plan = Path(directory) / "frozen.json"
            output = Path(directory) / "blind-run"
            config = validation.make_frozen_config(plan, jobs=1)
            self.assertEqual(config["design"]["seeds"], list(range(31001, 31011)))
            self.assertEqual(config["design"]["development_seeds_excluded"], [21001, 21002, 21003])
            checked = validation.validate_frozen_config(plan)
            self.assertEqual(checked["integrity_sha256"], config["integrity_sha256"])
            command = validation.run_frozen(plan, output, dry_run=True)
            self.assertIn("<OUTPUT_DIRECTORY>", validation.frozen_command(config))
            self.assertEqual(command[-1], str(output.resolve()))
            self.assertFalse(output.exists())
            with self.assertRaises(FileExistsError):
                validation.make_frozen_config(plan, jobs=1)

    def test_freeze_rejects_modified_design_or_sources(self):
        with tempfile.TemporaryDirectory() as directory:
            plan = Path(directory) / "frozen.json"
            validation.make_frozen_config(plan, jobs=1)
            config = json.loads(plan.read_text())
            config["design"]["seeds"][0] += 1
            plan.write_text(json.dumps(config))
            with self.assertRaisesRegex(ValueError, "integrity hash"):
                validation.validate_frozen_config(plan)


if __name__ == "__main__":
    unittest.main()
