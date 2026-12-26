"""Drive surface controls through the Python and JSON CLI interfaces."""
import copy
import json
import os
from pathlib import Path
import subprocess
import unittest

import rumbal

ROOT = Path(__file__).resolve().parents[1]
BIN = os.environ.get("RUMBAL_BIN", ROOT / "target/debug/rumbal")
EXAMPLE = ROOT / "examples/surface.json"


class SurfaceTests(unittest.TestCase):
    def test_file_stdin_and_script_return_the_same_report(self):
        case = json.loads(EXAMPLE.read_text())
        original = copy.deepcopy(case)
        self.assertTrue(rumbal.validate(case, binary=BIN)["valid"])
        report = rumbal.run(case, binary=BIN)
        self.assertEqual(case, original)
        direct = subprocess.run(
            [BIN, "run", EXAMPLE], check=True, capture_output=True, text=True
        )
        self.assertEqual(direct.stderr, "")
        self.assertEqual(json.loads(direct.stdout), report)
        self.assertEqual(report["kind"], "surface")
        self.assertTrue(report["links"]["short"]["capacity_active"])
        self.assertAlmostEqual(report["separator"]["feed_sm3_s"]["gas"], 0.88)
        self.assertLess(report["max_abs_pressure_error_pa"], 1e-5)

    def test_speed_and_choke_controls_change_required_bhp(self):
        case = json.loads(EXAMPLE.read_text())
        base = rumbal.run(case, binary=BIN)
        pump = next(e for e in case["network"]["links"] if e["id"] == "pump")
        pump["machine"]["speed_ratio"] = 0.85
        slow = rumbal.run(case, binary=BIN)
        self.assertGreater(slow["pressures_pa"]["W1"], base["pressures_pa"]["W1"])
        self.assertLess(slow["shaft_power_w"], base["shaft_power_w"])
        pump["choke"]["opening_fraction"] = 0.45
        throttled = rumbal.run(case, binary=BIN)
        self.assertAlmostEqual(
            throttled["links"]["pump"]["choke_drop_pa"],
            4 * slow["links"]["pump"]["choke_drop_pa"], places=6,
        )
        self.assertEqual(throttled["separator"], base["separator"])

    def test_unknown_control_and_infeasible_supply_fail_without_partial_output(self):
        case = json.loads(EXAMPLE.read_text())
        case["network"]["gas_lift"][0]["supply_pressure_pa"] = 2e6
        with self.assertRaisesRegex(rumbal.RumbalError, "insufficient gas lift"):
            rumbal.run(case, binary=BIN)
        case["network"]["links"][0]["machine"]["rpm"] = 3000
        with self.assertRaisesRegex(rumbal.RumbalError, "unknown field"):
            rumbal.validate(case, binary=BIN)
        payload = EXAMPLE.read_text().replace(
            '"W1": {"oil":', '"W1":{"oil":0,"gas":0,"water":0},"W1":{"oil":'
        )
        duplicate = subprocess.run(
            [BIN, "run", "-"], input=payload, capture_output=True, text=True
        )
        self.assertEqual(duplicate.returncode, 2)
        self.assertEqual(duplicate.stdout, "")
        self.assertIn("duplicate feed", json.loads(duplicate.stderr)["error"])
