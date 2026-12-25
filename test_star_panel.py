"""Fault injection for directed development tasks, using real engine outputs."""

import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

from bench_report import records, write
from bench_star import Task, _output_digest, random_references, run_panel, strategy_references
from bench_suite import ROOT, digest, read


class PlanningTests(unittest.TestCase):
    def test_random_controls_are_seed_ordered_and_keep_overlapping_methods(self):
        controls = random_references(range(10, 0, -1), 20)
        self.assertEqual(controls[1], ("sp14", "sp19", "sp15"))
        self.assertEqual(controls[10], ("sp11", "sp18", "sp00"))
        self.assertEqual(sum(int(r[2:]) for refs in controls.values() for r in refs), 358)
        self.assertTrue(all(len(set(refs)) == 3 for refs in controls.values()))
        refs = strategy_references(["sp00", "auto", "random3"], "sp00", controls[10])
        self.assertEqual([k for k, v in refs.items() if v == "sp00"], ["fixed", "auto15", "random3"])

    def test_task_key_preserves_direction_transform_and_content(self):
        t = Task("s1_h0.1", "sp01", "sp02", "a", "b", "engine")
        for change in [dict(ref="sp02", qry="sp01", ref_sha="b", qry_sha="a"),
                       dict(mode="rc"), dict(qry_sha="changed"), dict(execution_sha="new-options")]:
            self.assertNotEqual(t.key, replace(t, **change).key)

    def test_non_development_seeds_and_overcommit_rejected_before_generation(self):
        with self.assertRaisesRegex(ValueError, "development seeds"):
            run_panel(SimpleNamespace(seeds=[31001]))
        with self.assertRaisesRegex(ValueError, "budget"):
            run_panel(SimpleNamespace(seeds=[21001], jobs=4, threads=5))


@unittest.skipUnless((ROOT / "wga3").is_file(), "build ./wga3 to exercise task recovery")
class RecoveryTests(unittest.TestCase):
    def test_resume_repairs_only_uncommitted_corrupt_or_misdirected_tasks(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        out = Path(tmp.name) / "panel"
        args = SimpleNamespace(out=out, panel="tree", cp=None, wga=ROOT / "wga3",
                               jobs=1, threads=1, timeout=60, quick=True, no_repeats=False,
                               taxa=4, seeds=[21001], heights=[0.1], star_only=True,
                               references=["sp00", "auto", "random3"], resume=False)
        run_panel(args)
        with self.assertRaises(FileExistsError):
            run_panel(args)
        rows = list(records(out / "tasks.tsv"))
        unique = {r["key"]: r for r in rows}
        self.assertEqual(len(rows), 5 * 3)
        self.assertEqual(len(unique), 3 * len({r["ref"] for r in rows}))
        self.assertEqual(len(list(records(out / "pairs.tsv"))), 5 * 6)
        score_files = [out / f"{name}.tsv" for name in ("choices", "pairs", "per_tree", "summary", "distances")]
        scores = [digest(p) for p in score_files]
        for row in unique.values():
            r, q = map(Path, json.loads(row["command"])[-2:])
            self.assertEqual((list(read(r)), list(read(q))), ([row["ref"]], [row["qry"]]))

        broken = list(unique)[:4]
        first, truncated, reverse, invalid = [out / "tasks" / key / "1" for key in broken]
        (first / "result.json").unlink()  # interrupted before publication
        next((truncated / "logs").glob("*.out")).write_text("")
        manifest = reverse / "manifest.tsv"
        row, = records(manifest)
        cmd = json.loads(row["command"])
        cmd[-2:] = reversed(cmd[-2:])
        row["command"] = json.dumps(cmd)
        write(manifest, " ".join(row), [row.values()])
        # Even a self-consistent digest cannot substitute for an actual replay.
        next((invalid / "logs").glob("*.msa")).write_text(">wrong\nACGT\n")
        for directory in (reverse, invalid):
            path = directory / "result.json"
            receipt = json.loads(path.read_text())
            receipt["output_sha256"] = _output_digest(directory, unique[directory.parent.name]["id"])
            path.write_text(json.dumps(receipt))

        args.resume = True
        run_panel(args)
        self.assertEqual(scores, [digest(p) for p in score_files])
        attempts = list(records(out / "attempts.tsv"))
        self.assertEqual({r["key"] for r in attempts if r["attempt"] == "2"}, set(broken))
        self.assertEqual(sum(r["status"] == "ok" for r in attempts), len(unique))
        self.assertEqual(sum(r["status"] == "interrupted" for r in attempts), 1)
        self.assertEqual(sum(r["status"] == "corrupt" for r in attempts), 3)
        self.assertTrue((out / "verification.json").is_file())
        verified = digest(out / "verification.json")
        run_panel(args)
        self.assertEqual(verified, digest(out / "verification.json"))
        args.timeout += 1
        with self.assertRaisesRegex(ValueError, "same panel"):
            run_panel(args)
        args.timeout -= 1
        (out / "s21001_h0.1/raw.sp00.fa").write_text(">sp00\nACGT\n")
        with self.assertRaisesRegex(ValueError, "input digest"):
            run_panel(args)


if __name__ == "__main__":
    unittest.main()
