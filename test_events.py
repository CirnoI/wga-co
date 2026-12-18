import unittest
from dataclasses import replace
from random import Random

from Bio.Seq import reverse_complement as rc

from bench_events import breakpoints, equivalent_match, target_recall
from bench_strict import Event, match, replay


class EquivalentTests(unittest.TestCase):
    def setUp(self):
        self.ref = {"r": "GATATC"}
        self.qry = {"q": "GATATATC"}
        self.left = Event("r", "q", "+", "I", 1, 1, 2)
        self.right = replace(self.left, r=5, q=5)

    def test_shift_and_one_to_one(self):
        self.assertEqual(
            len(equivalent_match([self.left], [self.right] * 2, self.ref, self.qry)),
            1,
        )
        self.assertFalse(match([self.left], [self.right], k=2))
        self.assertEqual(
            equivalent_match([self.left], [self.left], self.ref, self.qry), {0: 0}
        )
        # The reverse complement uses forward query positions even on '-'.
        a, b = [
            replace(e, strand="-", q=8 - e.q - e.length)
            for e in (self.left, self.right)
        ]
        self.assertEqual(
            equivalent_match([a], [b], self.ref, {"q": rc(self.qry["q"])}), {0: 0}
        )

    def test_deletion(self):
        a, b = [replace(e, kind="D") for e in (self.left, self.right)]
        self.assertEqual(
            equivalent_match([a], [b], {"r": self.qry["q"]}, {"q": self.ref["r"]}),
            {0: 0},
        )

    def test_incompatible_event(self):
        for changes in [
            {"length": 1},
            {"kind": "D"},
            {"ref": "r2"},
            {"qry": "q2"},
            {"strand": "-"},
            {"q": 4},
            {"r": 3},
            {"q": 10, "r": 10},
        ]:
            with self.subTest(changes=changes):
                self.assertFalse(
                    equivalent_match(
                        [self.left],
                        [replace(self.right, **changes)],
                        self.ref,
                        self.qry,
                    )
                )

    def test_non_equivalent_and_adjacent(self):
        self.assertFalse(
            equivalent_match([self.left], [self.right], self.ref, {"q": "GATATGTC"})
        )
        self.assertFalse(
            equivalent_match([self.left], [self.right], {"r": "GATGTC"}, self.qry)
        )
        other = Event("r", "q", "+", "D", 3, 5, 1)
        for truth, pred in [
            ([self.left, other], [self.right]),
            ([self.left], [self.right, other]),
        ]:
            self.assertFalse(equivalent_match(truth, pred, self.ref, self.qry))


def row(ref, qry, r, q, size, strand="+", rn="r", qn="q", tp="P"):
    s = qry[q : q + size]
    if strand == "-":
        s = rc(s)
    matches = sum(a == b for a, b in zip(s, ref[r : r + size]))
    return f"{qn}\t{len(qry)}\t{q}\t{q + size}\t{strand}\t{rn}\t{len(ref)}\t{r}\t{r + size}\t{matches}\t{size}\t255\ttp:A:{tp}\tcg:Z:{size}M"


class BreakpointTests(unittest.TestCase):
    def setUp(self):
        rng = Random(123)
        self.r = "".join(rng.choices("ACGT", k=200))
        self.q = self.r[:80] + "A" * 1000 + self.r[80:]
        self.left = row(self.r, self.q, 0, 0, 80)
        self.right = row(self.r, self.q, 80, 1080, 120)
        self.event = Event("r", "q", "+", "I", 80, 80, 1000)

    def test_insert_and_delete(self):
        text = self.right + "\n" + self.left
        self.assertEqual(breakpoints(text, {"r": self.r}, {"q": self.q}), [self.event])
        self.assertEqual(replay(text, {"r": self.r}, {"q": self.q}), [])
        text = row(self.q, self.r, 0, 0, 80) + "\n" + row(self.q, self.r, 1080, 80, 120)
        self.assertEqual(
            breakpoints(text, {"r": self.q}, {"q": self.r}),
            [replace(self.event, kind="D")],
        )

    def test_negative_strand(self):
        q = rc(self.q)
        text = row(self.r, q, 0, 1120, 80, "-") + "\n" + row(self.r, q, 80, 0, 120, "-")
        self.assertEqual(
            breakpoints(text, {"r": self.r}, {"q": q}),
            [replace(self.event, q=120, strand="-")],
        )
        q = rc(self.r)
        text = (
            row(self.q, q, 0, 120, 80, "-") + "\n" + row(self.q, q, 1080, 0, 120, "-")
        )
        self.assertEqual(
            breakpoints(text, {"r": self.q}, {"q": q}),
            [replace(self.event, kind="D", q=120, strand="-")],
        )

    def test_overextension(self):
        for delta in (-11, -10, 5, 10, 11):
            x = 80 + delta
            text = (
                row(self.r, self.q, 0, 0, x)
                + "\n"
                + row(self.r, self.q, x, 1000 + x, 200 - x)
            )
            predictions = breakpoints(text, {"r": self.r}, {"q": self.q})
            self.assertEqual(bool(match([self.event], predictions)), abs(delta) <= 10)

    def test_records_strand_ambiguous_secondary(self):
        for right in [
            row(self.r, self.q, 80, 1080, 120, rn="r2"),
            row(self.r, self.q, 80, 1080, 120, qn="q2"),
            row(self.r, self.q, 80, 1080, 120, strand="-"),
            self.right + "\tam:i:1",
            self.right + "\tbg:i:1",
            self.right.replace("255", "0"),
            self.right.replace("tp:A:P", "tp:A:S"),
        ]:
            refs = {"r": self.r}
            qrys = {"q": self.q}
            if "r2" in right:
                refs["r2"] = self.r
            if "q2" in right:
                qrys["q2"] = self.q
            self.assertFalse(breakpoints(self.left + "\n" + right, refs, qrys))

    def test_chimera_repeat_and_double_gap(self):
        for r, q in [(self.r, self.q[:1080] + "C" * 120), ("A" * 200, "A" * 1200)]:
            text = row(r, q, 0, 0, 80) + "\n" + row(r, q, 80, 1080, 120)
            self.assertFalse(breakpoints(text, {"r": r}, {"q": q}))
        text = self.left + "\n" + row(self.r, self.q, 81, 1081, 119)
        self.assertFalse(breakpoints(text, {"r": self.r}, {"q": self.q}))

    def test_no_skipping_intervening_query_block(self):
        text = "\n".join(
            [self.left, self.right, row("A" * 100, self.q, 0, 200, 100, rn="r2")]
        )
        self.assertFalse(
            breakpoints(text, {"r": self.r, "r2": "A" * 100}, {"q": self.q})
        )


class TargetTests(unittest.TestCase):
    def test_recall_deduplicates_and_checks_coordinates(self):
        r, q = "GATTACA", "GATTACA"
        primary = row(r, q, 0, 0, 3)
        secondary = row(r, q, 2, 2, 5, tp="S")
        target = {("r", "q", i, "+", i) for i in range(len(r))}
        text = f"{primary}\n{secondary}\n{secondary}"
        self.assertEqual(target_recall(text, {"r": r}, {"q": q}, target), (3, 5, 7))
        wrong = {
            ("r", "q", 2, "-", 2),
            ("r", "q", 2, "+", 3),
            ("r2", "q", 2, "+", 2),
            ("r", "q2", 2, "+", 2),
        }
        self.assertEqual(target_recall(text, {"r": r}, {"q": q}, wrong), (0, 0, 0))
        with self.assertRaises(ValueError):
            target_recall(text.replace("5M", "4M"), {"r": r}, {"q": q}, target)

    def test_reverse_secondary_and_gap(self):
        r, q = "CGTA", "TACAG"
        text = "q\t5\t0\t5\t-\tr\t4\t0\t4\t4\t5\t60\ttp:A:S\tcg:Z:1=1I3="
        target = {("r", "q", i, "-", j) for i, j in enumerate([4, 2, 1, 0])}
        self.assertEqual(target_recall(text, {"r": r}, {"q": q}, target), (0, 4, 4))
