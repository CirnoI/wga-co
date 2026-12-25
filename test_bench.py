import io
import itertools
import unittest
from collections import Counter
from dataclasses import replace
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

import numpy as np
from bench_stress import shuffle_dinuc
from bench_pairwise import make_case, prediction_pairs, score_pairs
from bench_strict import Event, match, replay
from bench_suite import Run, fasta
from bench_tree import TreeScores, distance, representation, rf, simulate
from Bio import Phylo
from Bio.Seq import reverse_complement


class Strict(unittest.TestCase):
    def test_pairwise_exact_coordinate_score(self):
        truth = {(0, "+", 3), (1, "-", 7)}
        self.assertEqual(score_pairs([(0, "+", 3), (1, "-", 7)], truth)[:3], (1.0, 1.0, 1.0))
        self.assertEqual(score_pairs([(0, "+", 3), (0, "+", 3)], truth)[3:5], (1, 2))

    def test_pairwise_upstream_block_expansion(self):
        paf = "q\t10\t2\t6\t-\tr\t10\t1\t5\t4\t4\t60"
        pred, blocks, delta = prediction_pairs(paf, False)
        self.assertEqual(pred, [(1, "-", 5), (2, "-", 4), (3, "-", 3), (4, "-", 2)])
        self.assertEqual((blocks, delta), (1, 0))

    def test_pairwise_contiguous_inversion_truth(self):
        ref, qry, truth = make_case(123, 16000, 0.2, 0.2, at_mt=True)
        mapping = {(r, strand): q for r, strand, q in truth}
        self.assertEqual((len(ref), len(qry), len(mapping)), (16000, 16000, 16000))
        for r in (5999, 8000):
            self.assertEqual(mapping[r, "+"], r)
        for r in range(6000, 8000):
            self.assertEqual(mapping[r, "-"], 13999 - r)

    def test_axes(self):
        e = Event("r", "q", "+", "I", 2, 4, 2)
        for other in [
            replace(e, q=30),
            replace(e, ref="r2"),
            replace(e, qry="q2"),
            replace(e, strand="-"),
        ]:
            self.assertFalse(match([e], [other]))
        self.assertEqual(len(match([e], [e, e])), 1)
        self.assertEqual(len(match([e], [replace(e, r=99)], 100, None, 3)), 1)
        self.assertFalse(match([e], [replace(e, r=99)], None, None, 3))

    def test_max_cardinality(self):
        e = Event("r", "q", "+", "D", 3, 2, 1)
        self.assertEqual(
            match([e, replace(e, r=5)], [replace(e, r=4), replace(e, r=1)], k=2),
            {0: 1, 1: 0},
        )

    def test_replay(self):
        line = "q\t3\t0\t3\t-\tr\t4\t0\t4\t3\t4\t255\tcg:Z:1D3="
        refs = {"r": "AAAA"}
        qrys = {"q": "TTT"}
        self.assertEqual(
            replay(line, refs, qrys, (False, False)),
            [Event("r", "q", "-", "D", 0, 3, 1)],
        )
        self.assertEqual(replay("", refs, qrys), [])
        for bad in [line + "!", line[:-2] + "2=", line[:-2] + "3X"]:
            with self.assertRaises(ValueError):
                replay(bad, refs, qrys)

    def test_split(self):
        text = "q\t4\t2\t4\t+\tr\t2\t0\t1\t1\t2\t255\tbg:i:2\tcg:Z:1=1I\nq\t4\t0\t2\t+\tr\t2\t1\t2\t1\t2\t255\tbg:i:2\tcg:Z:1I1="
        self.assertEqual(
            replay(text, {"r": "AA"}, {"q": "AAAA"}),
            [Event("r", "q", "+", "I", 1, 3, 2)],
        )

    def test_negative_split_deletion(self):
        text = "q\t2\t1\t2\t-\tr\t4\t2\t4\t1\t2\t255\tbg:i:2\tcg:Z:1=1D\nq\t2\t0\t1\t-\tr\t4\t0\t2\t1\t2\t255\tbg:i:2\tcg:Z:1D1="
        self.assertEqual(
            replay(text, {"r": "AAAA"}, {"q": "TT"}),
            [Event("r", "q", "-", "D", 3, 1, 2)],
        )

    def test_records(self):
        line = "q\t2\t0\t2\t+\tr\t2\t0\t2\t2\t2\t255\tcg:Z:2="
        refs = {"r": "AA", "r2": "AA"}
        qrys = {"q": "AA", "q2": "AA"}
        self.assertEqual(
            replay(
                line + "\n" + line.replace("r", "r2").replace("q", "q2"), refs, qrys
            ),
            [],
        )
        with self.assertRaises(ValueError):
            replay(line + "\n" + line, refs, qrys)

    def test_project_negative(self):
        with TemporaryDirectory() as d:
            p = Path(d)
            ref = fasta(p / "r", {"r": "TACG"})
            qry = fasta(p / "q", {"q": "CGT"})
            paf = p / "result"
            paf.write_text("q\t3\t0\t3\t-\tr\t4\t1\t4\t3\t3\t255\tcg:Z:3=")
            msa = fasta(p / "msa", {"r": "-ACG"})
            Run.validate_pair(paf, msa, ref, qry, "test", False)
            fasta(msa, {"r": "-CGT"})
            with self.assertRaises(ValueError):
                Run.validate_pair(paf, msa, ref, qry, "test", False)


class TreeTests(unittest.TestCase):
    def test_single_copy_truth_removes_the_shared_negative_axis_not_each_leafs_tail(self):
        # A and B each carry one mirrored site, but different ones. Both
        # negative columns must disappear without dropping the insertion at 4.
        tree = Phylo.read(io.StringIO("((a,b),(c,d));"), "newick")
        left, right = np.array([1, 2, 3, -2]), np.array([1, 3, 4, -4])
        rows = {"a": "ACGG", "b": "AGCT", "c": "ACGG", "d": "AGCT"}
        sites = {"a": left, "b": right, "c": left, "d": right}
        with TemporaryDirectory() as tmp:
            scores = TreeScores(Path(tmp), Path(tmp), tree, rows, sites)
            self.assertEqual(scores.single_copy_truth(), {
                "a": "ACG-", "b": "A-GC", "c": "ACG-", "d": "A-GC",
            })
            self.assertEqual(scores.t["a", "c"][0], 4)

    def test_rf(self):
        def tree(s):
            return Phylo.read(io.StringIO(s), "newick")

        a = tree("((A,B),(C,D));")
        self.assertEqual(rf(a, tree("(A,B,(D,C));")), 0)
        self.assertEqual(rf(a, tree("(A,C,(B,D));")), 1)
        with self.assertRaises(ValueError):
            rf(a, tree("(A,C,(B,E));"))

    def test_transform(self):
        tree, data, _ = simulate(3, 0.1, 6, 64)
        for tip in tree.get_terminals():
            self.assertAlmostEqual(tree.distance(tip), 0.1)
        for seq, ids, k in data.values():
            self.assertEqual(len(ids), len(set(ids)))
            s, x = representation(seq, ids, k, "both")
            self.assertTrue(np.array_equal(np.roll(x[::-1], k), ids))
            r = reverse_complement(s)
            self.assertEqual(r[-k:] + r[:-k], seq)

    def test_distance(self):
        self.assertEqual(distance("AN-T", "ACGT"), (2, 0.0, 0.0))
        self.assertEqual(distance("N", "-"), (0, None, None))
        self.assertEqual(distance("AAAA", "ACGT"), (4, 0.75, None))

    def test_dinuc(self):
        s = "ACCGTGTTGAACCCATATCG"
        t = shuffle_dinuc(s, Random(7))
        self.assertEqual(Counter(itertools.pairwise(s)), Counter(itertools.pairwise(t)))
