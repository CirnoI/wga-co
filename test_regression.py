"""Unit tests for frozen regression case normalization and selection."""

import hashlib
import unittest

import bench_regression as regression


class RegressionNormalizationTests(unittest.TestCase):
    def test_primary_records_are_sorted_and_secondary_is_ignored(self):
        paf = (
            'q\t4\t0\t4\t+\tr\t4\t0\t4\t4\t4\t60\ttp:A:P\tcg:Z:4=\n'
            'q\t4\t0\t4\t+\tr\t4\t0\t4\t4\t4\t0\ttp:A:S\n'
            'q2\t4\t0\t4\t-\tr\t4\t0\t4\t4\t4\t0\ttp:A:P\tam:i:1\tcg:Z:4X\n'
        )
        records = regression.normalize(paf)
        self.assertEqual(len(records), 2)
        self.assertEqual(records, sorted(records))
        self.assertEqual(records[0][-2:], (False, '4='))
        self.assertTrue(records[1][-2])

    def test_mapping_diff_reports_added_lost_and_replacements(self):
        lost_row = ('q', 4, 0, 4, '+', 'r', 4, 0, 4, 4, 4, False, '4=')
        added_row = ('q', 4, 0, 4, '-', 'r', 4, 0, 4, 4, 4, True, '4X')
        self.assertEqual(regression.diff_records([lost_row], [added_row]),
                         ([], [], [(lost_row, added_row)]))
        self.assertEqual(regression.diff_records([lost_row], []), ([lost_row], [], []))
        self.assertEqual(regression.diff_records([], [added_row]), ([], [added_row], []))

    def test_reconstructed_held_fixture_matches_frozen_manifest(self):
        ref, qry, truth, events = regression.held_pair('H_cp_low')
        wrap = lambda name, seq: (f'>{name}\n' + ''.join(seq[i:i + 80] + '\n'
                           for i in range(0, len(seq), 80))).encode()
        self.assertEqual(hashlib.sha256(wrap('H_cp_low_ref', ref)).hexdigest(),
                         'b91b29d34a675f499aba2be07a9cc905cab4d1812e8d66c98f092045183124dc')
        self.assertEqual(hashlib.sha256(wrap('H_cp_low_qry', qry)).hexdigest(),
                         'a3b3d1a4b8a83d6fd66a02cbdfdf54ad0624d9dbc309728d02eaac77f375e75a')
        self.assertIsNotNone(truth)
        self.assertGreater(len(events), 0)

    def test_suite_selection_allows_one_case_override(self):
        args = regression.parse_args(['--suite', 'nightly', '--only', 'real_low', '--only', 'H_mt16k'])
        self.assertEqual(regression.select_cases(args), ['real_low', 'H_mt16k'])
        self.assertIn('real_low', regression.SUITES['nightly'])
        self.assertEqual(regression.cpu_set(None), min(__import__('os').sched_getaffinity(0)))

    def test_interleaved_speed_summary_uses_per_case_medians(self):
        rows = []
        for tool, vals in (('baseline', (10.0, 12.0)), ('candidate', (5.0, 4.0))):
            for rep, wall in enumerate(vals):
                rows.append({'case': 'real_low', 'tool': tool, 'phase': 'measure', 'rep': rep,
                             'status': 'ok', 'wall_s': wall, 'cpu_s': wall - 0.1,
                             'maxrss_kib': 1000, 'blocks': 2})
        summary, suite_speedup = regression.speed_summary(rows, 2)
        self.assertEqual(summary[0]['baseline_median_wall_s'], 11.0)
        self.assertEqual(summary[0]['candidate_median_wall_s'], 4.5)
        self.assertAlmostEqual(summary[0]['speedup'], 11 / 4.5)
        self.assertAlmostEqual(suite_speedup, 11 / 4.5)


if __name__ == '__main__':
    unittest.main()
