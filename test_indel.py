import unittest
from collections import Counter

from bench_indel import (
    archive, block, coordinates, decision, optimal, repeated, score, windows,
)


class TestOptimal(unittest.TestCase):
    def test_gap_breakpoint_is_not_two_paths(self):
        for length, cost in [(1, 21), (2, 24), (12, 54), (13, 55)]:
            ref = "T" * length + "A"
            path = "D" * length + "="
            self.assertEqual(score(path), 3 - cost)
            self.assertEqual(optimal(ref, "A", path), (path, False))
            self.assertEqual(optimal("A", ref, path.replace("D", "I")),
                             (path.replace("D", "I"), False))

    def test_equal_slide_changes_coordinates_but_not_score(self):
        new, multiple = optimal("AC", "AAC", "I==")
        self.assertTrue(multiple)
        self.assertEqual(new, "=I=")
        self.assertEqual(score(new), score("I=="))
        self.assertEqual(coordinates("AC", "AAC", new, 3, "-", 11), [7, 5])
        self.assertEqual(coordinates("AC", "AAC", "I==", 3, "-", 11), [6, 5])

    def test_strict_gain_and_fixed_endpoints(self):
        new, multiple = optimal("AC", "AGC", "IX=")
        self.assertFalse(multiple)
        self.assertEqual(new, "=I=")
        self.assertEqual(score(new) - score("IX="), 7)
        self.assertEqual(coordinates("AC", "AGC", new, 3, "+", 11), [3, 5])
        with self.assertRaisesRegex(ValueError, "endpoint"):
            coordinates("AC", "AGC", "=I", 3, "+", 11)

    def test_no_decision_on_short_sample_or_exact_threshold(self):
        self.assertEqual(decision(0, 0, 0), "insufficient")
        self.assertEqual(decision(199, 199, 0), "insufficient")
        self.assertEqual(decision(200, 198, 0), "review")
        self.assertEqual(decision(200, 199, 1), "review")
        self.assertEqual(decision(200, 199, 0), "stop")


class TestWindows(unittest.TestCase):
    def scan(self, path, ambiguous=False, copies=(), start=0, base="A"):
        skipped = Counter()
        ref = base * (start + len(path) - path.count("I"))
        qry = base * (start + len(path) - path.count("D"))
        result = list(windows(path, ref, qry, start, start, ambiguous, copies, skipped))
        return [(col, r, q, s) for col, r, q, _, _, s in result], skipped

    def test_cluster_and_adjacent_nonoverlapping_windows(self):
        a = "=" * 12
        first, second = a + "II=D" + a, a + "I" + a
        self.assertEqual(self.scan(first + second),
                         ([(0, 0, 0, first), (28, 26, 27, second)], {}))
        self.assertEqual(self.scan(first + second[1:]),
                         ([(0, 0, 0, first)], {"overlap": 1}))

    def test_incomplete_anchor_origin_and_budget(self):
        a = "=" * 12
        self.assertEqual(self.scan(a[1:] + "I" + a), ([], {"origin": 1}))
        self.assertEqual(self.scan("D" + a, start=5), ([], {"block_edge": 1}))
        self.assertEqual(self.scan(a + "I"), ([], {"origin": 1}))
        for op in "ID":
            self.assertEqual(self.scan(a + op * 73 + a), ([], {"over_budget": 1}))
            self.assertEqual(len(self.scan(a + op * 72 + a)[0]), 1)

    def test_ambiguity_and_repeats(self):
        a = "=" * 12
        path = a + "DD" + a
        self.assertEqual(self.scan(path, ambiguous=True), ([], {"ambiguous": 1}))
        self.assertEqual(self.scan(path, base="N"), ([], {"non_acgt": 1}))
        self.assertEqual(self.scan(path, copies=[repeated("A" * 26)]), ([], {"repeat": 1}))
        # The second copy occurs only on the reverse strand, across the origin.
        self.assertIn("A" * 12, repeated("T" * 6 + "A" * 12 + "T" * 6))

    def test_reverse_paf_and_score_validation(self):
        line = "q\t16\t4\t7\t-\tr\t10\t1\t3\t2\t3\t0\ttp:A:P\tAS:i:-15\tam:i:1\tcg:Z:1=1I1="
        self.assertEqual(block(line), ("=I=", 1, 9, "-", True))
        with self.assertRaisesRegex(ValueError, "score"):
            block(line.replace("-15", "-14"))

    def test_non_development_seed_rejected_before_read(self):
        with self.assertRaisesRegex(ValueError, "development tree"):
            next(archive(None, "s31001_h0.1"))


if __name__ == "__main__":
    unittest.main()
