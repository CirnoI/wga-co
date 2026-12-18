import unittest
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

import bench_pairwise as pair


BLOCK = "q\t4\t0\t4\t+\tr\t4\t0\t4\t4\t4\t60"
PAF = BLOCK + "\ttp:A:P\tcg:Z:4="
LOG = "[ext] replayFail=0 | total 1 ms\n[out] blocks=1 status=ok | total 1 ms\n"
EMPTY = "[ext] replayFail=0\n[out] blocks=0 status=no_hits | total 1 ms\n"
NO_ANCHORS = "[pass2] 锚点=0 | 1 ms\nWARN: 无锚点（-f 400 过高？）\n"


class Validation(unittest.TestCase):
    def check(self, text, stderr=LOG, tool="wga_co", status="ok"):
        return pair.validate_output(tool, status, text, stderr, {"r": "ACGT"}, {"q": "ACGT"})

    def test_local_zero_and_error_exits(self):
        self.assertEqual(pair.exit_status("wga_co", 0, "", EMPTY), "no_hits")
        self.assertEqual(self.check("", EMPTY, status="no_hits"), ([], []))
        for code, log in [(0, ""), (0, LOG), (1, EMPTY), (1, NO_ANCHORS), (1, "ERROR: input")]:
            self.assertNotIn(pair.exit_status("wga_co", code, "", log), pair.SUCCESS)

    def test_upstream_zero_requires_explicit_diagnostic(self):
        for tool in pair.TOOLS[1:]:
            for diagnostic in (NO_ANCHORS, "[out] blocks=0 (跨记录跳过 1) ref 覆盖=0 bp"):
                self.assertEqual(pair.exit_status(tool, 1, "", diagnostic), "no_hits")
                self.assertEqual(self.check("", diagnostic, tool, "no_hits"), ([], []))
                for code, stdout, log in [(0, "", diagnostic), (2, "", diagnostic),
                                           (1, BLOCK, diagnostic), (1, "", "ERROR: open\n" + diagnostic)]:
                    self.assertNotIn(pair.exit_status(tool, code, stdout, log), pair.SUCCESS)
            for err in ("", "ERROR: empty ref FASTA", "[out] blocks=1", "WARN: other warning"):
                self.assertEqual(pair.exit_status(tool, 1, "", err), "exit_1")

    def test_strict_upstream_fields(self):
        records, _ = self.check(BLOCK, "[out] blocks=1", "upstream_wga3")
        self.assertEqual(pair.covered_span(records + records), 4)
        for index, bad in enumerate(("other", "5", "-1", "0", "?", "other", "5", "5", "9", "5", "6", "256")):
            fields = BLOCK.split("\t")
            fields[index] = bad
            with self.subTest(index=index), self.assertRaises(ValueError):
                self.check("\t".join(fields), "[out] blocks=1", "upstream_wga3")
        with self.assertRaises(ValueError):
            self.check(BLOCK, "[out] blocks=2", "upstream_wga3")

    def test_replay_and_malformed_output(self):
        for text in (PAF, PAF.replace("+", "-")):
            records, events = self.check(text)
            self.assertEqual((len(records), events), (1, []))
        for text in (BLOCK, "short", PAF + "!", PAF + "\nshort", PAF + "\tcg:Z:4=",
                     PAF.replace("4=", "4X"), PAF.replace("4=", "9999999999I4="),
                     PAF.replace("tp:A:P", "tp:A:S"), PAF.replace("4\t4\t60", "3\t4\t60")):
            with self.subTest(text=text), self.assertRaises(ValueError):
                self.check(text)
        with self.assertRaisesRegex(ValueError, "overlapping"):
            self.check(PAF + "\n" + PAF, LOG.replace("blocks=1", "blocks=2"))
        for log in ("", EMPTY, LOG.replace("=0", "=01"), LOG.replace("=0", "=1"),
                    LOG.replace("blocks=1", "blocks=10"), LOG + "replayFail=1"):
            with self.subTest(log=log), self.assertRaises(ValueError):
                self.check(PAF, log)


class Scoring(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.out = Path(directory.name)
        self.ref = pair.fasta(self.out / "ref.fa", {"r": "ACGT"})
        self.qry = pair.fasta(self.out / "qry.fa", {"q": "ACGT"})
        self.truth = {(i, "+", i) for i in range(4)}

    def test_matched_control_and_indel_truth(self):
        params = (99004, 16000, 0.22, 0.22, True)
        ref, qry, truth = pair.make_case(*params, invert=False)
        inv_ref, inv_qry, _ = pair.make_case(*params)
        self.assertEqual(ref, inv_ref)
        self.assertEqual(inv_qry, qry[:6000] + pair.organelle.rc(qry[6000:8000]) + qry[8000:])
        self.assertEqual(truth, {(r, "+", r) for r in range(16000)})
        ref, qry, truth, gaps = pair.make_indel_case()
        ins, deletion = gaps
        self.assertEqual(len(qry), len(ref) + ins.length - deletion.length)
        self.assertEqual(len(truth), len(ref) - deletion.length)
        self.assertIn((deletion.r + deletion.length, "+", deletion.q), truth)
        self.assertIn((ins.r, "+", ins.q + ins.length), truth)
        self.assertEqual(len(pair.gap_columns(gaps)), ins.length + deletion.length)

    def test_indel_only_replayable_tools_and_gap_errors(self):
        qry = pair.fasta(self.qry, {"q": "ACTGT"})
        truth = {(0, "+", 0), (1, "+", 1), (2, "+", 3), (3, "+", 4)}
        text = "q\t5\t0\t5\t+\tr\t4\t0\t4\t4\t5\t60\tcg:Z:2=1I2="
        for anchor, expected in [(2, 1.0), (3, 0.8)]:
            event = pair.Event("r", "q", "+", "I", anchor, 2, 1)
            with patch.object(pair, "run_one", return_value=([], "ok", 1, 1, 1024, text, LOG)) as run:
                _, metrics, _, errors = pair.run_cases(SimpleNamespace(repeats=1),
                    [("indel", self.ref, qry)], {"indel": truth}, {"indel": [event]})
            self.assertFalse(errors)
            self.assertEqual([call.args[0] for call in run.call_args_list], ["wga_co", "wga_co"])
            self.assertEqual(metrics[0][5], 1)
            self.assertAlmostEqual(metrics[0][12], expected)

    def test_failures_excluded_from_synthetic_and_real(self):
        def fake_run(tool, ref, qry, args, tag):
            if tag.endswith(".r1"):
                return [], "no_hits", 1, 1, None, "", EMPTY
            return [], "ok", 999, 1, 4096, PAF.replace("4=", "4X"), LOG

        cases = [(name, self.ref, self.qry) for name in ("positive", "real")]
        with patch.object(pair, "run_one", side_effect=fake_run), patch.object(pair, "TOOLS", ("wga_co",)):
            runs, metrics, real, errors = pair.run_cases(SimpleNamespace(repeats=2), cases,
                                                        {"positive": self.truth}, {})
        self.assertEqual(len(errors), 4)  # Both warmups and both first measurements.
        self.assertEqual((runs[0][4], real[0][3]), ("validation_error", "validation_error"))
        self.assertIsNone(real[0][9])
        self.assertEqual(real[1][9], 0)
        self.assertEqual(len(metrics), 1)
        self.assertEqual(metrics[0][3:9], [0, 0, 0, 0, 0, 4])
        metrics.append(["positive", "wga_co", 0, 1, 1, 1])  # Stale invalid score.
        pair.write_summary(self.out, runs, metrics, real, 2, errors)
        report = (self.out / "summary.md").read_text()
        self.assertIn("2/4 (50.00%)", report)
        self.assertIn("1/2 | 0.00000 | 0.00000 | 0.00000 | NA | 1.000 | NA", report)
        self.assertIn("1/2 | 1.000 | 0.00000% | NA", report)
        self.assertNotIn("999", report)
        pair.write_summary(self.out, runs[:1], [], real[:1], 1, errors)
        self.assertIn("0/1 | NA | NA | NA", (self.out / "summary.md").read_text())

    def test_real_runner_failure_records_exit_and_time(self):
        executable = self.out / "fail-tool"
        executable.write_text("#!/bin/sh\necho 'ERROR: bad input' >&2\nexit 1\n")
        executable.chmod(0o755)
        local = self.out / "wga3"
        upstream = self.out / "upstream"
        upstream.mkdir()
        (self.out / "logs").mkdir()
        shutil.copy(executable, local)
        shutil.copy(executable, upstream / "wga_cp")
        shutil.copy(executable, upstream / "wga3")
        args = SimpleNamespace(wga=local, upstream=upstream, out=self.out, timeout=5)
        cmd, status, wall, cpu, rss, stdout, stderr = pair.run_one(
            "wga_co", self.ref, self.qry, args, "failure"
        )
        self.assertEqual(status, "exit_1")
        self.assertGreaterEqual(wall, 0)
        self.assertEqual(stdout, "")
        self.assertIn("ERROR: bad input", stderr)
        self.assertIsNotNone(cpu)
        self.assertIsNotNone(rss)


if __name__ == "__main__":
    unittest.main()
