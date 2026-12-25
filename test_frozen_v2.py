"""Unit and fault-injection tests for v2 frozen panel design, blind isolation, recovery, and verification."""

import csv
import json
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np

import bench_frozen_v2 as frozen_v2
import bench_report as report_mod
import bench_validation as validation
from bench_suite import ROOT, digest


WGA_BIN = ROOT / "bench_runs/v13/wga3_final"
if not WGA_BIN.is_file():
    WGA_BIN = ROOT / "wga3"


def _make_dev_drill_design(path, *, seeds=(21001, 21002), heights=(0.02, 0.1), taxa=4, quick=True):
    rng_seed = 1401
    rng = np.random.default_rng(rng_seed)
    random_refs = {
        str(s): [f"sp{i:02d}" for i in rng.choice(taxa, 3, replace=False)]
        for s in sorted(seeds)
    }
    design = {
        "format": validation.DESIGN_FORMAT_V2,
        "name": "test-dev-drill",
        "panel_type": "dev_drill",
        "seeds": list(seeds),
        "excluded_seeds": [31001, 81001],
        "heights": list(heights),
        "taxa": taxa,
        "quick": quick,
        "no_repeats": False,
        "strategies": ["fixed", "auto15", "random3"],
        "fixed_reference": "sp00",
        "random_reference_rng_seed": rng_seed,
        "random_references": random_refs,
        "include_direct": True,
        "include_transforms": True,
        "transform_modes": ["rot", "rc", "both"],
        "transform_strategies": ["fixed", "auto15"],
        "include_single_copy": True,
        "include_mafft": True,
        "engine_args": [],
        "local_refinement": {"enabled": False, "decision": "stop_h12"},
        "execution_policy": {
            "max_jobs": 4,
            "max_total_threads": 16,
            "memory_limit_gib_per_process": 6,
            "reserved_system_memory_gib": 4,
            "wga_timeout_s": 120,
            "mafft_timeout_s": 300,
            "retry_max_attempts": 2,
            "retry_on_timeout": False,
            "blas_threads": 1,
        },
        "statistics": {
            "bootstrap_unit": "independent_seed_cluster",
            "bootstrap_replicates": 200,
            "bootstrap_seed": 7554,
            "ci_alpha": 0.05,
        },
        "thresholds": {
            "primary_height": 0.1,
            "primary_mae_rel_reduction_min": 0.25,
            "primary_ci_low_gt": 0.0,
            "random_control_ci_low_gt": 0.0,
            "low_mid_mae_increase_max": 0.0001,
            "projected_f1_drop_max": 0.001,
            "valid_columns_rel_drop_max": 0.005,
            "direct_f1_drop_max": 0.001,
            "rf_nonzero_not_worse": True,
            "splits_not_worse": True,
            "speed_rss_overhead_max": 0.2,
        },
    }
    Path(path).write_text(json.dumps(design, indent=2) + "\n")
    return design


class V2FreezeAndDryRunTests(unittest.TestCase):
    def test_official_panel_v14_freeze_check_and_dry_run(self):
        design_path = ROOT / "panel_v14.json"
        self.assertTrue(design_path.is_file())
        with tempfile.TemporaryDirectory() as tmp:
            plan = Path(tmp) / "frozen_v2.json"
            out = Path(tmp) / "blind_preview"
            cfg = validation.make_frozen_v2_config(
                design_path, plan, wga=WGA_BIN, jobs=4, threads=4
            )
            self.assertEqual(cfg["format"], validation.FORMAT_V2)
            self.assertEqual(cfg["design"]["seeds"], list(range(81001, 81011)))
            self.assertEqual(len(cfg["execution"]["cpu_affinity"]), 16)
            self.assertEqual(cfg["execution"]["max_alignment_threads_total"], 16)
            bounds = cfg["task_bounds"]
            self.assertEqual(bounds["trees"], 30)
            self.assertEqual(bounds["physical_wga_min"], 9054)
            self.assertEqual(bounds["physical_wga_max"], 11325)
            self.assertEqual(bounds["physical_mafft_tasks"], 30)

            checked = validation.validate_frozen_config(plan)
            self.assertEqual(checked["integrity_sha256"], cfg["integrity_sha256"])

            summary = validation.run_frozen(plan, out, dry_run=True)
            self.assertEqual(summary["format"], validation.FORMAT_V2)
            self.assertEqual(summary["task_bounds"], bounds)
            self.assertFalse(out.exists())

            with self.assertRaises(FileExistsError):
                validation.make_frozen_v2_config(design_path, plan, wga=WGA_BIN, jobs=4, threads=4)

    def test_freeze_and_check_reject_invalid_designs_and_tampering(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            # 1. Blind design containing dev seed, v1 seed, or quick=True
            base = json.loads((ROOT / "panel_v14.json").read_text())
            for label, mut in [
                ("dev_seed", lambda d: d["seeds"].__setitem__(0, 21001)),
                ("v1_seed", lambda d: d["seeds"].__setitem__(0, 31001)),
                ("quick_true", lambda d: d.__setitem__("quick", True)),
                ("bad_random_table", lambda d: d["random_references"]["81001"].reverse()),
            ]:
                with self.subTest(case=label):
                    bad = json.loads(json.dumps(base))
                    mut(bad)
                    p = tmp / f"{label}.json"
                    p.write_text(json.dumps(bad))
                    with self.assertRaises(ValueError):
                        validation.make_frozen_v2_config(p, tmp / f"{label}.frozen.json", wga=WGA_BIN)

            # 2. dev_drill design with blind seed or excluded seed rejected
            drill_ex = tmp / "bad_drill_excluded.json"
            _make_dev_drill_design(drill_ex, seeds=(81001, 81002))
            with self.assertRaisesRegex(ValueError, "overlap with excluded_seeds"):
                validation.make_frozen_v2_config(drill_ex, tmp / "bad_drill_ex.frozen.json", wga=WGA_BIN)

            drill_p = tmp / "bad_drill.json"
            _make_dev_drill_design(drill_p, seeds=(81002, 81003))
            with self.assertRaisesRegex(ValueError, "restricted to development seeds"):
                validation.make_frozen_v2_config(drill_p, tmp / "bad_drill.frozen.json", wga=WGA_BIN)

            # 3. Over-budget jobs / threads rejected
            good_drill = tmp / "good_drill.json"
            _make_dev_drill_design(good_drill)
            with self.assertRaisesRegex(ValueError, "exceeds execution_policy"):
                validation.make_frozen_v2_config(
                    good_drill, tmp / "over_jobs.frozen.json", wga=WGA_BIN, jobs=5, threads=1
                )
            with self.assertRaisesRegex(ValueError, "exceeds execution_policy"):
                validation.make_frozen_v2_config(
                    good_drill, tmp / "over_threads.frozen.json", wga=WGA_BIN, jobs=4, threads=5
                )

            # 4. Tampering frozen plan fields rejected (both without & with recomputed hash)
            plan = tmp / "valid.frozen.json"
            validation.make_frozen_v2_config(good_drill, plan, wga=WGA_BIN, jobs=2, threads=1)
            raw_cfg = json.loads(plan.read_text())

            # Without recomputing integrity_sha256
            tampered = json.loads(json.dumps(raw_cfg))
            tampered["design"]["thresholds"]["primary_mae_rel_reduction_min"] = 0.01
            p_hash = tmp / "tampered_hash.json"
            p_hash.write_text(json.dumps(tampered))
            with self.assertRaisesRegex(ValueError, "integrity hash"):
                validation.validate_frozen_config(p_hash)

            # With recomputed integrity_sha256 but mismatched extra_args
            tampered2 = json.loads(json.dumps(raw_cfg))
            tampered2["wga"]["extra_args"] = ["--rescue-short-inv"]
            tampered2["integrity_sha256"] = validation.canonical_digest(tampered2)
            p_args = tmp / "tampered_args.json"
            p_args.write_text(json.dumps(tampered2))
            with self.assertRaisesRegex(ValueError, "extra_args"):
                validation.validate_frozen_config(p_args)

            # With recomputed integrity_sha256 but forged source_sha256
            tampered3 = json.loads(json.dumps(raw_cfg))
            tampered3["source_sha256"]["bench_frozen_v2.py"] = "0" * 64
            tampered3["integrity_sha256"] = validation.canonical_digest(tampered3)
            p_src = tmp / "tampered_src.json"
            p_src.write_text(json.dumps(tampered3))
            with self.assertRaisesRegex(ValueError, "source changed"):
                validation.validate_frozen_config(p_src)


class V2BlindIsolationAndRecoveryTests(unittest.TestCase):
    def test_blind_isolation_fault_injection_resume_and_independent_verification(self):
        if not WGA_BIN.is_file() or shutil.which("mafft") is None:
            self.skipTest("wga3 binary or mafft unavailable")

        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            design_path = tmp / "drill_design.json"
            plan_path = tmp / "drill_frozen.json"
            out_dir = tmp / "drill_run"
            _make_dev_drill_design(design_path, seeds=(21001, 21002), heights=(0.02, 0.1), taxa=4, quick=True)
            cfg = validation.make_frozen_v2_config(
                design_path, plan_path, wga=WGA_BIN, jobs=2, threads=1
            )

            # Dry run creates nothing
            preview = validation.run_frozen(plan_path, out_dir, dry_run=True)
            self.assertFalse(out_dir.exists())
            self.assertEqual(preview["task_bounds"]["trees"], 4)
            self.assertEqual(preview["task_bounds"]["physical_mafft_tasks"], 4)

            # Phase 1: blind execution with --skip-unblind
            blind_manifest = validation.run_frozen(plan_path, out_dir, skip_unblind=True)
            self.assertEqual(blind_manifest["failed_tasks"], 0)
            self.assertTrue((out_dir / "blind_manifest.json").is_file())
            self.assertTrue((out_dir / "run_plan.json").is_file())
            self.assertTrue((out_dir / "progress.json").is_file())

            # Strict blind isolation checks: no scored/truth outputs exist yet
            for forbidden in (
                "per_tree.tsv",
                "summary.tsv",
                "pairs.tsv",
                "distances.tsv",
                "decision.tsv",
                "verification.json",
            ):
                self.assertFalse((out_dir / forbidden).exists(), f"{forbidden} must not exist before unblinding")

            # progress.json contains no truth/score metrics
            progress_text = (out_dir / "progress.json").read_text().lower()
            for leaked in ("mae", "bias", "f1", "oracle", "truth", "rf"):
                self.assertNotIn(leaked, progress_text)

            # inputs/ contains zero truth files; truth/ holds truth files
            for tree_dir in (out_dir / "inputs").iterdir():
                self.assertFalse((tree_dir / "truth.nwk").exists())
                self.assertFalse((tree_dir / "sites.npz").exists())
                self.assertTrue((out_dir / "truth" / tree_dir.name / "truth.nwk").is_file())
                self.assertTrue((out_dir / "truth" / tree_dir.name / "sites.npz").is_file())

            # Phase 2: inject 5 distinct physical task faults (4 WGA + 1 MAFFT)
            run_plan = json.loads((out_dir / "run_plan.json").read_text())
            physical, _ = frozen_v2._build_task_graph(cfg, run_plan["selected"], run_plan["inputs_sha256"])
            wga_tasks = [t for t in physical if t.kind == "wga"]
            mafft_tasks = [t for t in physical if t.kind == "mafft"]
            self.assertGreaterEqual(len(wga_tasks), 4)
            self.assertEqual(len(mafft_tasks), 4)

            t_interrupt, t_trunc, t_misdir, t_bad_msa = wga_tasks[:4]
            t_bad_mafft = mafft_tasks[0]
            injected_keys = {t.key for t in (t_interrupt, t_trunc, t_misdir, t_bad_msa, t_bad_mafft)}

            # Fault 1: interrupted (remove result.json)
            (out_dir / "tasks" / t_interrupt.key / "1" / "result.json").unlink()

            # Fault 2: truncated PAF output (digest mismatch)
            d_trunc = out_dir / "tasks" / t_trunc.key / "1"
            (d_trunc / "logs" / f"{t_trunc.tag}.out").write_text("")

            # Fault 3: reversed inputs in manifest.tsv + forged output digest
            d_mis = out_dir / "tasks" / t_misdir.key / "1"
            man_path = d_mis / "manifest.tsv"
            with man_path.open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            cmd = json.loads(rows[0]["command"])
            cmd[-2], cmd[-1] = cmd[-1], cmd[-2]
            rows[0]["command"] = json.dumps(cmd)
            with man_path.open("w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
                w.writeheader()
                w.writerows(rows)
            rec = json.loads((d_mis / "result.json").read_text())
            rec["output_sha256"] = frozen_v2._output_digest_wga(d_mis, t_misdir.tag)
            (d_mis / "result.json").write_text(json.dumps(rec))

            # Fault 4: corrupted MSA bases + forged output digest (must fail Run.validate_pair)
            d_msa = out_dir / "tasks" / t_bad_msa.key / "1"
            msa_p = d_msa / "logs" / f"{t_bad_msa.tag}.msa"
            lines = msa_p.read_text().splitlines()
            # Flip first nucleotide of the projected row
            seq_idx = next(i for i, line in enumerate(lines) if not line.startswith(">"))
            first_ch = lines[seq_idx][0]
            lines[seq_idx] = ("G" if first_ch != "G" else "A") + lines[seq_idx][1:]
            msa_p.write_text("\n".join(lines) + "\n")
            rec = json.loads((d_msa / "result.json").read_text())
            rec["output_sha256"] = frozen_v2._output_digest_wga(d_msa, t_bad_msa.tag)
            (d_msa / "result.json").write_text(json.dumps(rec))

            # Fault 5: corrupted MAFFT alignment + forged output digest
            d_mf = out_dir / "tasks" / t_bad_mafft.key / "1"
            mf_out = d_mf / "logs" / f"{t_bad_mafft.tag}.out"
            mf_lines = mf_out.read_text().splitlines()
            s_idx = next(i for i, line in enumerate(mf_lines) if not line.startswith(">"))
            mf_lines[s_idx] = "NNNN" + mf_lines[s_idx][4:]
            mf_out.write_text("\n".join(mf_lines) + "\n")
            rec = json.loads((d_mf / "result.json").read_text())
            rec["output_sha256"] = frozen_v2._output_digest_mafft(d_mf, t_bad_mafft.tag)
            (d_mf / "result.json").write_text(json.dumps(rec))

            # Phase 3: resume & unblind
            ver1 = validation.run_frozen(plan_path, out_dir, resume=True)
            self.assertEqual(ver1["incomplete_stars"], 0)
            self.assertEqual(ver1["physical_tasks"], len(physical))

            # Check ONLY the 5 fault-injected tasks retried to attempt 2
            attempts = list(report_mod.records(out_dir / "attempts.tsv"))
            max_attempt_by_key = {}
            for row in attempts:
                max_attempt_by_key[row["key"]] = max(max_attempt_by_key.get(row["key"], 0), int(row["attempt"]))
            retried = {k for k, a in max_attempt_by_key.items() if a == 2}
            self.assertEqual(retried, injected_keys)
            self.assertEqual(len(attempts), len(physical) + len(injected_keys))

            # Check dev_drill decision labels never claim blind pass
            decisions = list(report_mod.records(out_dir / "decision.tsv"))
            self.assertTrue(decisions)
            self.assertTrue(all(r["status"].startswith("dev_drill_") for r in decisions))
            self.assertTrue((out_dir / "transforms_summary.tsv").is_file())
            self.assertTrue((out_dir / "report.md").is_file())

            # Phase 4: independent verifier agrees exactly
            verify_out = tmp / "verified_v2.tsv"
            v_per_tree, v_summary = report_mod.verify_frozen_v2_results(out_dir, verify_out)
            self.assertEqual(len(v_per_tree), 4 * 5)  # 4 trees * (fixed, auto15, random1..3)
            self.assertEqual(len(v_summary), 2 * 3)  # 2 baselines * (0.02, 0.1, all)
            self.assertTrue(verify_out.is_file())
            self.assertTrue((tmp / "verified_v2_summary.tsv").is_file())

            # Phase 5: idempotent second --resume yields identical verification.json
            ver2 = validation.run_frozen(plan_path, out_dir, resume=True)
            self.assertEqual(ver1, ver2)

            # Phase 6: tampering per_tree.tsv or pairs.tsv is caught by verifier
            per_tree_p = out_dir / "per_tree.tsv"
            orig_pt = per_tree_p.read_text()
            pt_lines = orig_pt.splitlines()
            cols = pt_lines[1].split("\t")
            cols[8] = "0.999999"  # mae_W_T
            pt_lines[1] = "\t".join(cols)
            per_tree_p.write_text("\n".join(pt_lines) + "\n")
            with self.assertRaises(ValueError):
                report_mod.verify_frozen_v2_results(out_dir)
            per_tree_p.write_text(orig_pt)

            # Tampering blind_manifest.json is caught by verifier
            bm_p = out_dir / "blind_manifest.json"
            orig_bm = bm_p.read_text()
            bm_obj = json.loads(orig_bm)
            bm_obj["failed_tasks"] = 1
            bm_p.write_text(json.dumps(bm_obj))
            with self.assertRaisesRegex(ValueError, "integrity hash"):
                report_mod.verify_frozen_v2_results(out_dir)
            bm_p.write_text(orig_bm)


if __name__ == "__main__":
    unittest.main()
