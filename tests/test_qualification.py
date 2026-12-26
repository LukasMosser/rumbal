"""Regression tests for the offline example review manifest."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

from bench.qualification import audit

ROOT = Path(__file__).resolve().parents[1]
BIN = Path(os.environ.get("RUMBAL_BIN", ROOT / "target/debug/rumbal")).resolve()


class QualificationTests(unittest.TestCase):
    def test_complete_replay_preserves_the_independent_review_boundary(self):
        files = sorted((ROOT / "examples").glob("*.json"))
        script = ROOT / "bench/qualification/audit.py"
        args = [sys.executable, str(script), "--binary", str(BIN)]
        p = subprocess.run(args, check=True, capture_output=True)
        manifest = json.loads(p.stdout)
        self.assertEqual(manifest["verification"], "passed")
        self.assertEqual(manifest["independent_qualification"], "pending")
        self.assertEqual(manifest["field_validation"], "not_established")
        self.assertEqual(manifest["passed"], len(files))
        self.assertEqual(manifest["sha256"]["binary"], hashlib.sha256(BIN.read_bytes()).hexdigest())
        for path, row in zip(files, manifest["cases"], strict=True):
            self.assertEqual(row["file"], f"examples/{path.name}")
            self.assertEqual(row["input_sha256"], hashlib.sha256(path.read_bytes()).hexdigest())
            self.assertEqual(len(row["report_sha256"]), 64)
            self.assertTrue(row["limitation"])
            self.assertTrue(row["interfaces_agree"])
            self.assertTrue(row["checks"])
            self.assertFalse(row["failed_checks"])
        # The full release invocation must refuse to silently drop an extension.
        strict = subprocess.run(args + ["--require-all"], capture_output=True)
        self.assertEqual(strict.returncode, int(bool(manifest["absent_extensions"])))
        reviewed = json.loads(strict.stdout)
        self.assertEqual(reviewed["missing"], manifest["absent_extensions"])
        self.assertEqual(reviewed["cases"], manifest["cases"])

    def test_truncated_schedule_and_hidden_inventory_drift_fail(self):
        case_path = ROOT / "examples/connected_black_oil.json"
        model = json.loads(case_path.read_bytes())
        report = audit.parse(audit.run_cli(BIN, "run", case_path))
        # Opposite tank errors cancel at field level. Leave all solver-reported
        # residuals untouched to test the independent cumulative reconstruction.
        state = report["states"][3]
        state["tanks"][0]["inventory_sm3"]["oil"] += 2.0
        state["tanks"][1]["inventory_sm3"]["oil"] -= 2.0
        metrics = audit.numerical_checks(model, report, None)
        self.assertTrue(metrics["balance_error_sm3"]["passed"])
        self.assertFalse(metrics["inventory_closure_sm3"]["passed"])
        self.assertIn("states/3/", metrics["inventory_closure_sm3"]["worst_at"])
        del report["states"][3]
        with self.assertRaisesRegex(ValueError, "timesteps"):
            audit.numerical_checks(model, report, None)

    def test_two_interfaces_agreeing_on_the_wrong_result_still_fail(self):
        case = ROOT / "examples/gas.json"
        result = audit.parse(audit.run_cli(BIN, "run", case))
        validation = audit.parse(audit.run_cli(BIN, "validate", case))
        result["rows"][2]["remaining_gas_sm3"] += 1
        api = audit.wrapper(ROOT / "python/rumbal/__init__.py")
        outputs = [audit.canonical(x) for x in (validation, result)]
        with patch.object(audit, "run_cli", side_effect=outputs), patch.object(
            api, "run", return_value=result
        ):
            row = audit.audit_case(case, BIN, api, result["engine_version"])
        self.assertEqual(row["verification"], "failed")
        self.assertTrue(row["interfaces_agree"])
        self.assertIn("inventory_error_sm3", row["failed_checks"])

    def test_mismatched_api_result_and_nonfinite_json_fail(self):
        case = ROOT / "examples/black_oil.json"
        api = audit.wrapper(ROOT / "python/rumbal/__init__.py")
        version = audit.run_cli(BIN, "--version").decode().split()[1]
        with patch.object(api, "run", return_value={}):
            row = audit.audit_case(case, BIN, api, version)
        self.assertEqual(row["verification"], "failed")
        self.assertIn("disagree", row["error"])
        for data in ('{"x":1,"x":2}', '{"x":NaN}', '{"x":1e999}'):
            with self.assertRaises(ValueError):
                audit.parse(data)

    def test_calibration_replays_and_checks_holdouts_separately(self):
        case = {
            "kind": "history_match",
            "observations": [
                dict(path="/rows/0/x", measured=3.0, sigma=0.5),
                dict(path="/rows/1/x", measured=5.0, sigma=2.0, holdout=True),
            ],
        }
        report = {
            "converged": True, "fitted_model": {}, "data_chi_square": 4.0,
            "holdout_chi_square": 1.0,
            "observations": [
                dict(path="/rows/0/x", predicted=2.0, holdout=False, standardized_residual=-2.0),
                dict(path="/rows/1/x", predicted=7.0, holdout=True, standardized_residual=1.0),
            ],
        }

        def replay(_):
            return {"rows": [{"x": 2.0}, {"x": 7.0}]}

        checks = audit.numerical_checks(case, report, replay)
        self.assertTrue(all(m["passed"] for m in checks.values()))
        report["holdout_chi_square"] = 0.0
        checks = audit.numerical_checks(case, report, replay)
        self.assertFalse(checks["holdout_chi_error"]["passed"])
