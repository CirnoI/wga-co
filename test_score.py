import itertools
import csv
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from bench_report import (
    _dev_summary,
    records,
    report,
    write,
    recompute_star_pairs,
    tree_method_comparisons,
    validate_star_pair_distances,
    validate_tree_distance_rows,
)
from bench_suite import digest
from bench_tree import (
    expected_alignment_strand,
    score_projected_pairs,
    validate_pair_matrix,
)


class ProjectedPairScoringTests(unittest.TestCase):
    def setUp(self):
        self.sites = {name: np.array([1, 2, 3, 4]) for name in "abcd"}
        self.mapped = {
            "a": np.array([1, 2, 3, 4]),
            "b": np.array([1, 2, 3, 0]),
            "c": np.array([1, 2, 99, 4]),
            "d": np.array([1, 2, 3, 4]),
        }
        self.forward = {
            name: np.ones(4, dtype=bool) for name in self.sites
        }
        self.forward["d"][2] = False

    def test_four_leaf_matrix_has_all_six_pairs_and_checked_denominators(self):
        rows = score_projected_pairs(self.sites, self.mapped, self.forward)
        self.assertEqual(len(rows), 6)
        scores = {(a, b): (tp, pred, truth, f1) for a, b, tp, pred, truth, f1 in rows}
        self.assertEqual(scores["a", "b"], (3, 3, 4, 6 / 7))
        self.assertEqual(scores["a", "c"], (3, 4, 4, 0.75))
        self.assertEqual(scores["a", "d"], (3, 4, 4, 0.75))

    def test_no_hits_remains_in_truth_denominator(self):
        mapped = dict(self.mapped)
        mapped["b"] = np.zeros(4, dtype=np.int64)
        forward = dict(self.forward)
        forward["b"] = np.zeros(4, dtype=bool)
        rows = score_projected_pairs(self.sites, mapped, forward)
        row = next(row for row in rows if row[:2] == ("a", "b"))
        self.assertEqual(row[2:5], (0, 0, 4))
        self.assertEqual(row[5], 0.0)

    def test_distance_matrix_requires_exact_unordered_pair_set(self):
        names = "abcd"
        complete = {pair: (4, 0.0, 0.0) for pair in itertools.combinations(names, 2)}
        self.assertEqual(validate_pair_matrix(complete, names), set(complete))
        with self.assertRaisesRegex(ValueError, "incomplete pair matrix"):
            validate_pair_matrix(dict(list(complete.items())[:-1]), names, "manual")
        with self.assertRaisesRegex(ValueError, "duplicate taxon"):
            validate_pair_matrix(complete, "aabc")

    def test_reverse_complement_strand_depends_on_both_reference_and_query(self):
        self.assertEqual(expected_alignment_strand("raw", "sp00", "sp02", "sp00"), "+")
        self.assertEqual(expected_alignment_strand("rot", "sp00", "sp02", "sp00"), "+")
        self.assertEqual(expected_alignment_strand("rc", "sp00", "sp02", "sp00"), "-")
        self.assertEqual(expected_alignment_strand("rc", "sp02", "sp00", "sp00"), "-")
        self.assertEqual(expected_alignment_strand("rc", "sp02", "sp03", "sp00"), "+")
        self.assertEqual(expected_alignment_strand("both", "sp02", "sp03", "sp00"), "+")


class TreeReportIntegrityTests(unittest.TestCase):
    def setUp(self):
        self.rows = []
        for method, delta in [
            ("T", 0.0),
            ("D", 0.01),
            ("P_sp00", 0.02),
            ("W_raw_sp00", 0.03),
            ("P_sp02", 0.04),
            ("W_raw_sp02", 0.05),
        ]:
            for a, b in itertools.combinations("abcd", 2):
                self.rows.append(
                    {
                        "tree": "s1_h0.1",
                        "method": method,
                        "a": a,
                        "b": b,
                        "jc": str(0.1 + delta),
                    }
                )

    def test_dynamic_reference_comparisons_include_non_first_reference(self):
        methods = {row["method"] for row in self.rows} | {
            "P_fixed",
            "P_auto",
            "W_raw_fixed",
            "W_raw_auto",
        }
        comparisons = set(tree_method_comparisons(methods))
        self.assertIn(("W_raw_sp02", "P_sp02"), comparisons)
        self.assertIn(("W_raw_sp02", "T"), comparisons)
        self.assertIn(("W_raw_sp00", "P_sp00"), comparisons)
        self.assertIn(("W_raw_fixed", "P_fixed"), comparisons)
        self.assertIn(("W_raw_auto", "P_auto"), comparisons)

    def test_duplicate_and_missing_pair_rows_are_rejected(self):
        validate_tree_distance_rows(self.rows)
        with self.assertRaisesRegex(ValueError, "duplicate pair"):
            validate_tree_distance_rows(self.rows + [self.rows[0]])
        missing = [
            row
            for row in self.rows
            if not (row["method"] == "W_raw_sp02" and (row["a"], row["b"]) == ("a", "b"))
        ]
        with self.assertRaisesRegex(ValueError, "incomplete pair matrix"):
            validate_tree_distance_rows(missing)

    def test_na_jc_is_still_counted_as_a_present_pair(self):
        rows = [dict(row) for row in self.rows]
        target = next(
            row
            for row in rows
            if row["method"] == "W_raw_sp02" and (row["a"], row["b"]) == ("a", "b")
        )
        target["jc"] = "NA"
        lookup, expected = validate_tree_distance_rows(rows)
        self.assertEqual(len(expected["s1_h0.1"]), 6)
        self.assertIsNone(lookup["s1_h0.1", "a", "b"]["W_raw_sp02"])

    def test_reference_star_pair_rejects_the_wrong_projection_truth_matrix(self):
        row = {
            "tree": "s1_h0.1",
            "reference": "sp02",
            "a": "sp00",
            "b": "sp01",
            "T": "0.1",
            "P": "0.2",
            "W": "0.3",
        }
        lookup = {
            ("s1_h0.1", "sp00", "sp01"): {
                "T": 0.1,
                "P_sp00": 0.15,
                "P_sp02": 0.2,
                "W_raw_sp02": 0.3,
            }
        }
        validate_star_pair_distances([row], lookup)
        row["P"] = "0.15"
        with self.assertRaisesRegex(ValueError, "P matrix for this reference"):
            validate_star_pair_distances([row], lookup)


class StarPairTableTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.folder = Path(self.tmp.name)
        tree = self.folder / "s1_h0.1"
        tree.mkdir()
        taxa = ["sp00", "sp01", "sp02", "sp03"]
        (tree / "raw.fa").write_text("".join(f">{name}\nACGT\n" for name in taxa))
        with (self.folder / "choices.tsv").open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["tree", "strategy", "id", "ref", "score", "rank", "selected"])
            writer.writerow(["s1_h0.1", "auto15", "sp02", "sp02", 0, 1, 1])
        self.rows = []
        for strategy, reference, w in [
            ("fixed", "sp00", 0.15),
            ("auto15", "sp02", 0.13),
        ]:
            for a, b in itertools.combinations(taxa, 2):
                self.rows.append(
                    ["s1_h0.1", strategy, reference, a, b, 4, 4, 4, 1.0, 0.10, 0.12, w]
                )

    def tearDown(self):
        self.tmp.cleanup()

    def write_rows(self, rows):
        with (self.folder / "star_pairs.tsv").open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(
                [
                    "tree", "strategy", "reference", "a", "b", "truth_sites",
                    "pred", "tp", "f1", "T", "P", "W",
                ]
            )
            writer.writerows(rows)

    def test_recomputes_complete_fixed_and_auto_star_pairs(self):
        self.write_rows(self.rows)
        result = recompute_star_pairs(self.folder)
        self.assertEqual(len(result), 2)
        by_strategy = {row[1]: row for row in result}
        self.assertAlmostEqual(by_strategy["fixed"][8], 0.05)
        self.assertAlmostEqual(by_strategy["auto15"][8], 0.03)
        self.assertEqual(by_strategy["fixed"][3], 6)
        self.assertEqual(by_strategy["auto15"][3], 6)

    def test_recompute_rejects_missing_duplicate_and_bad_f1(self):
        self.write_rows(self.rows[:-1])
        with self.assertRaisesRegex(ValueError, "incomplete star pair matrix"):
            recompute_star_pairs(self.folder)
        self.write_rows(self.rows + [self.rows[0]])
        with self.assertRaisesRegex(ValueError, "duplicate leaf pair"):
            recompute_star_pairs(self.folder)
        invalid = [list(row) for row in self.rows]
        invalid[0][8] = 0.5
        self.write_rows(invalid)
        with self.assertRaisesRegex(ValueError, "F1 does not match"):
            recompute_star_pairs(self.folder)


class DevelopmentStarTests(unittest.TestCase):
    def setUp(self):
        from bench_star import random_references

        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        tree = "s1_h0.1"
        (self.folder / tree).mkdir()
        names = [f"sp{i:02d}" for i in range(4)]
        raw = self.folder / tree / "raw.fa"
        raw.write_text("".join(f">{name}\nACGT\n" for name in names))
        self.args = dict(panel="tree", star_only=True, quick=True, jobs=1, seeds=[1], heights=[0.1],
                         taxa=4, references=["sp00", "auto", "random3"])
        (self.folder / "config.json").write_text(json.dumps({"args": self.args}))
        random = random_references([1], 4)[1]
        self.refs = {"fixed": "sp00", "auto15": "sp01", **{f"random{i}": r for i, r in enumerate(random, 1)}}
        choices, tasks, pairs, distances, trees, splits = [], [], [], [], [], []
        physical = sorted(set(self.refs.values()))
        for strategy, ref in self.refs.items():
            for name in names if strategy == "auto15" else [ref]:
                choices.append([tree, strategy, name, ref, int(name != ref), int(name == ref), digest(raw)])
            for a, b in itertools.combinations(names, 2):
                tp = 4 if ref in (a, b) else 2
                pairs.append([tree, strategy, ref, a, b, 4, 4, tp, tp / 4, 0.1,
                              0.1 if ref in (a, b) else 0.09, 0.1 + self.error(ref), "v1"])
        for ref in physical:
            tasks.extend([f"{tree}.raw.{ref}.{q}", "ok", 0, 1, 0] for q in names if q != ref)
        for method in ["T", *(prefix + ref for ref in physical for prefix in ("P_", "W_raw_"))]:
            ref = method[-4:]
            w = method.startswith("W_")
            bias = self.error(ref) if w else (-0.005 if method.startswith("P_") else 0)
            changed = method == "W_raw_sp00"
            trees.append([tree, method, 6, int(changed), bias, abs(bias)])
            splits.append([tree, method, json.dumps([names[:2]] if changed else []),
                           json.dumps([[names[0], names[2]]] if changed else [])])
            for a, b in itertools.combinations(names, 2):
                dropped = method.startswith("P_") and ref not in (a, b)
                jc = 0.09 if dropped else 0.1 + (bias if w else 0)
                distances.append([tree, method, a, b, 3 if dropped else 4, 0.1, jc, 0.1])
        self.tables = {
            "choices": ("tree strategy id ref score selected input_sha256", choices),
            "runs": ("id status replayFail wall_s extended", tasks),
            "manifest": ("id", [[t[0]] for t in tasks]),
            "pairs": ("tree strategy reference a b truth_sites pred tp f1 T P W version", pairs),
            "distances": ("tree method a b sites p jc truth_jc", distances),
            "trees": ("tree method valid_pairs rf bias mae", trees),
            "splits": ("tree method missing extra", splits),
            "lost": ("tree ref shared_lost", [[tree, r, 1] for r in physical]),
        }
        for name, (header, rows) in self.tables.items():
            write(self.folder / f"{name}.tsv", header, rows)

    @staticmethod
    def error(ref):
        return {"sp00": 0.04, "sp01": -0.01, "sp02": 0.02, "sp03": 0.03}[ref]

    def test_shared_stars_direct_pairs_and_random_mean_before_pairing(self):
        report(self.folder)
        rows = {r["strategy"]: r for r in records(self.folder / "per_tree.tsv")}
        self.assertEqual(set(rows), set(self.refs))
        self.assertEqual(float(rows["fixed"]["direct_f1"]), 1)
        self.assertEqual(float(rows["fixed"]["mean_f1"]), 0.75)
        self.assertEqual(json.loads(rows["fixed"]["missing"]), [["sp00", "sp01"]])
        self.assertAlmostEqual(float(rows["auto15"]["bias_W_T"]), -0.01)
        self.assertAlmostEqual(float(rows["auto15"]["mae_W_P"]), 0.005)
        summary = {r["baseline"]: r for r in records(self.folder / "summary.tsv") if r["height"] == "0.1"}
        self.assertAlmostEqual(float(summary["fixed"]["base_minus_auto"]), 0.03)
        self.assertAlmostEqual(float(summary["fixed"]["relative_reduction"]), 0.75)
        random_e = sum(abs(self.error(self.refs[f"random{i}"])) for i in (1, 2, 3)) / 3
        self.assertAlmostEqual(float(summary["random3"]["base_minus_auto"]), random_e - 0.01)
        self.assertEqual(summary["random3"]["ci95_low"], "NA")
        self.assertEqual(summary["random3"]["paired_seeds"], "1")

    def test_rejects_missing_strategy_matrix_and_invalid_pairs(self):
        pairs = self.tables["pairs"][1]
        for name, bad_rows in [
            ("pairs", [r for r in pairs if r[1] != "random1"]),
            ("distances", [r for r in self.tables["distances"][1] if r[1] != "P_sp01"]),
            ("pairs", [*pairs[:-1], [*pairs[-1][:7], -1, -0.25, *pairs[-1][9:]]]),
            ("pairs", [*pairs[:-1], [*pairs[-1][:11], "inf", "v1"]]),
            ("pairs", [*pairs[:-1], [*pairs[-1][:2], "sp99", *pairs[-1][3:]]]),
        ]:
            with self.subTest(name=name):
                header, original = self.tables[name]
                write(self.folder / f"{name}.tsv", header, bad_rows)
                with self.assertRaises(ValueError):
                    report(self.folder)
                write(self.folder / f"{name}.tsv", header, original)
        self.args["seeds"].append(2)
        (self.folder / "config.json").write_text(json.dumps({"args": self.args}))
        with self.assertRaisesRegex(ValueError, "instances"):
            report(self.folder)

    def test_incomplete_jc_does_not_shrink_denominator(self):
        for name in ("pairs", "distances", "trees", "splits"):
            header, rows = self.tables[name]
            for row in rows:
                if name == "pairs" and row[2:5] == ["sp00", "sp00", "sp01"]:
                    row[11] = None
                if row[1] == "W_raw_sp00":
                    if name == "distances" and row[2:4] == ["sp00", "sp01"]:
                        row[6] = None
                    if name == "trees":
                        row[2:4] = [5, None]
                    if name == "splits":
                        row[2:] = [None, None]
            write(self.folder / f"{name}.tsv", header, rows)
        report(self.folder)
        row = next(r for r in records(self.folder / "per_tree.tsv") if r["strategy"] == "fixed")
        self.assertEqual((row["pairs"], row["valid_pairs"], row["mae_W_T"]), ("6", "5", "NA"))
        summary = next(r for r in records(self.folder / "summary.tsv") if r["baseline"] == "fixed")
        self.assertEqual((summary["status"], summary["base_minus_auto"]), ("incomplete_jc", "NA"))

    def test_standalone_control_has_valid_instances_but_no_contrast(self):
        control = dict(mae_W_T=0.01, bias_W_T=-0.01, mae_W_P=0.01, bias_W_P=-0.01,
                       mae_P_T=0, mean_f1=0.99, mean_sites=4, rf_nonzero=0, splits=0)
        summary = _dev_summary(0.1, "fixed", {1: control}, {}, {1: 1})
        self.assertEqual(summary["valid_instances"], 1)
        self.assertEqual(summary["status"], "unpaired")
        self.assertNotIn("base_minus_auto", summary)

    def test_height_cluster_draws_and_comparison_direction(self):
        def metrics(e):
            return dict(mae_W_T=e, bias_W_T=e, mae_W_P=e, bias_W_P=e, mae_P_T=0,
                        mean_f1=1, mean_sites=4, rf_nonzero=0, splits=0)

        seeds = {i: i // 3 for i in range(6)}
        a = {i: metrics(v) for i, v in enumerate([1, 1, 10, 3, 3, 3])}
        b = {i: metrics(2) for i in seeds}
        forward = _dev_summary("all", "fixed", a, b, seeds)
        reverse = _dev_summary("all", "fixed", b, a, seeds)
        self.assertEqual(forward["base_minus_auto"], -reverse["base_minus_auto"])
        self.assertEqual((forward["ci95_low"], forward["ci95_high"]), (1, 2))
        self.assertEqual((reverse["ci95_low"], reverse["ci95_high"]), (-2, -1))
        self.assertEqual((forward["wins"], forward["losses"]), (4, 2))
        self.assertEqual(json.loads(forward["leave_one_seed_out"]), {"0": 1, "1": 2})


class TopologyAndDiagnosticTests(unittest.TestCase):
    def test_four_leaf_nj_split_change_hand_verified(self):
        from bench_tree import _split_differences, infer, rf

        names = ["a", "b", "c", "d"]
        # True tree ((a,b),(c,d)) with internal branch = 0.08
        truth_dm = {
            ("a", "b"): (1000, 0.02, 0.02),
            ("c", "d"): (1000, 0.02, 0.02),
            ("a", "c"): (1000, 0.10, 0.10),
            ("a", "d"): (1000, 0.10, 0.10),
            ("b", "c"): (1000, 0.10, 0.10),
            ("b", "d"): (1000, 0.10, 0.10),
        }
        # Perturbed tree ((a,c),(b,d))
        flipped_dm = {
            ("a", "c"): (1000, 0.02, 0.02),
            ("b", "d"): (1000, 0.02, 0.02),
            ("a", "b"): (1000, 0.10, 0.10),
            ("a", "d"): (1000, 0.10, 0.10),
            ("b", "c"): (1000, 0.10, 0.10),
            ("c", "d"): (1000, 0.10, 0.10),
        }
        t_true = infer(names, truth_dm)
        t_same = infer(names, truth_dm)
        t_flip = infer(names, flipped_dm)
        self.assertEqual(_split_differences(t_true, t_same), (set(), set()))
        self.assertEqual(rf(t_true, t_same), 0.0)
        missing, extra = _split_differences(t_true, t_flip)
        self.assertEqual(missing, {("a", "b")})
        self.assertEqual(extra, {("a", "c")})
        self.assertEqual(rf(t_true, t_flip), 1.0)

    def test_legacy_star_archive_replay_matches_historical_rf_and_bias(self):
        from bench_report import verify_legacy_star_results
        from bench_suite import ROOT

        posthoc = ROOT / "bench_runs/v14_medoid_posthoc_20261218/results"
        archive = ROOT / "bench_runs/v13_validation/blind16_resume_20261216/combined"
        if not (posthoc / "pairs.tsv").is_file() or not (archive / "trees.tsv").is_file():
            self.skipTest("historical v1.3/v1.4 archive absent")

        per_tree, summaries = verify_legacy_star_results(posthoc)
        self.assertEqual(len(per_tree), 60)  # 30 trees * 2 strategies
        # Check T non-zero RF count = 1/30 from archived trees.tsv
        t_rows = [r for r in records(archive / "trees.tsv") if r["method"] == "T"]
        self.assertEqual(len(t_rows), 30)
        self.assertEqual(sum(float(r["rf"]) > 0 for r in t_rows), 1)
        # Check high-height fixed/auto non-zero RF = 4/10 and 3/10, W-T bias = +0.0047326 / +0.0029060
        h01_fixed = [r for r in per_tree if r[1] == "0.1" and r[2] == "fixed"]
        h01_auto = [r for r in per_tree if r[1] == "0.1" and r[2] == "auto"]
        self.assertEqual(sum(r[11] > 0 for r in h01_fixed), 4)
        self.assertEqual(sum(r[11] > 0 for r in h01_auto), 3)
        bias_row = next(r for r in summaries if r[0] == "0.1" and r[1] == "bias")
        self.assertAlmostEqual(bias_row[2], 0.0047326, places=6)
        self.assertAlmostEqual(bias_row[3], 0.0029060, places=6)

    def test_regression_detector_coordinate_diff_and_indel_distances(self):
        import bench_diag as diag

        # Regression detector
        pt_rows = [
            {"tree": "s1_h0.02", "strategy": "fixed", "mae_W_T": "0.001", "splits": "0"},
            {"tree": "s1_h0.02", "strategy": "auto15", "mae_W_T": "0.002", "splits": "1"},
        ]
        tr_rows = [{"tree": "s1_h0.1", "mode": "rc", "jc_raw": "0.20", "jc_transform": "0.21"}]
        findings = diag.detect_regressions(pt_rows, tr_rows)
        kinds = {f["kind"] for f in findings}
        self.assertEqual(kinds, {"mae_regression", "split_regression", "transform_jc_shift_rc"})

        # Coordinate diff: site 1 unchanged, site 2 lost, site 3 replaced, site 4 strand flipped, site 5 added
        ha1 = np.array([1, 2, 3, 4, 0])
        hb1 = np.array([1, 2, 3, 4, 0])
        fa1 = np.array([True, True, True, True, True])
        fb1 = np.array([True, True, True, True, True])
        ha2 = np.array([1, 0, 3, 4, 5])
        hb2 = np.array([1, 0, 99, 4, 5])
        fa2 = np.array([True, True, True, True, True])
        fb2 = np.array([True, True, True, False, True])
        diff = diag._pair_coordinate_diff(ha1, fa1, hb1, fb1, ha2, fa2, hb2, fb2)
        self.assertEqual(diff["added"], 1)
        self.assertEqual(diff["added_tp"], 1)
        self.assertEqual(diff["lost"], 1)
        self.assertEqual(diff["lost_tp"], 1)
        self.assertEqual(diff["replaced"], 1)
        self.assertEqual(diff["strand_changed"], 1)

        # Indel boundary distances from PAF CIGAR: 4=2D4= on ref len 10 -> boundaries at 3 and 6
        paf = "q\t8\t0\t8\t+\tr\t10\t0\t10\t8\t10\t60\ttp:A:P\tcg:Z:4=2D4=\n"
        dist = diag._indel_boundary_distances(paf, 10)
        self.assertEqual(dist.tolist(), [3, 2, 1, 0, 1, 1, 0, 1, 2, 3])

    def test_structure_independent_examples_and_breakpoint_scoring(self):
        import bench_structure as struct

        ex = list(struct.independent_examples(count=3))
        self.assertEqual(len(ex), 12)  # 3*2 inv50 + 3*2 move200+
        inv_seeds = {row[2] for row in ex if row[1].startswith("indep_inv50")}
        move_seeds = {row[2] for row in ex if row[1].startswith("indep_move200p")}
        self.assertEqual(inv_seeds, {82001, 82002, 82003})
        self.assertEqual(move_seeds, {83001, 83002, 83003})
        for _, label, _, r, q, x, k, dest, strand, _ in ex:
            self.assertEqual(len(r), 10000)
            self.assertEqual(len(q), 10000)
            self.assertTrue(0 <= x < len(r) and 0 <= dest <= len(q) - k)
            expected_seg = r[x : x + k] if strand == "+" else struct.rc(r[x : x + k])
            self.assertEqual(q[dest : dest + k], expected_seg, label)

        # Exact breakpoint match -> bp_0=bp_2=bp_10=1
        paf_exact = "q\t100\t20\t70\t-\tr\t100\t20\t70\t50\t50\t60\ttp:A:P\tcg:Z:50=\n"
        _, correct, false_inv, wrong, bp0, bp2, bp10 = struct.score(paf_exact, 20, 50, 20, "-", "+")
        self.assertEqual((correct, false_inv, wrong, bp0, bp2, bp10), (50, 0, 0, 1, 1, 1))


if __name__ == "__main__":
    unittest.main()
