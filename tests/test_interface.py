"""Exercise the public JSON boundary, including failures, without a Python physics fork."""
import copy
import json
import math
import os
from pathlib import Path
import subprocess
import unittest

import rumbal

ROOT = Path(__file__).resolve().parents[1]
BIN = os.environ.get("RUMBAL_BIN", ROOT / "target/debug/rumbal")


def case(name):
    return json.loads((ROOT / "examples" / f"{name}.json").read_text())


class InterfaceTests(unittest.TestCase):
    def test_each_example_has_one_answer_across_file_stdin_and_python(self):
        for name in ("gas", "gas_history", "oil_balance", "black_oil",
                     "connected_black_oil", "lift", "well", "network",
                     "multiphase_lift", "gathering", "surface", "history_match", "optimize", "completion_rates", "production"):
            with self.subTest(name=name):
                model = case(name)
                original = copy.deepcopy(model)
                self.assertTrue(rumbal.validate(model, binary=BIN)["valid"])
                report = rumbal.run(model, binary=BIN)
                self.assertEqual(model, original)
                from_file = subprocess.run(
                    [BIN, "run", ROOT / "examples" / f"{name}.json"],
                    capture_output=True, check=True, text=True
                )
                self.assertEqual(from_file.stderr, "")
                self.assertEqual(report, json.loads(from_file.stdout))
                self.assertEqual(report["schema_version"], 1)
                self.assertEqual(report["kind"], name)
                self.assertTrue(report["engine_version"])

    def test_failures_have_no_partial_output(self):
        invalid = [
            ("{", "invalid case"),
            (json.dumps(dict(case("well"), schema_version=9)), "schema_version"),
            (json.dumps(dict(case("well"), rate_m3_day=42)), "unknown field"),
            (json.dumps(dict(case("lift"), outlet_pressure_pa=0)), "positive"),
        ]
        late_failure = case("network")
        late_failure["schedule"][-1]["source_m3_s"]["east"] = -10.0
        invalid.append((json.dumps(late_failure), "period 3"))
        for payload, reason in invalid:
            with self.subTest(reason=reason):
                p = subprocess.run([BIN, "run"], input=payload, capture_output=True, text=True)
                self.assertEqual(p.returncode, 2)
                self.assertEqual(p.stdout, "")
                self.assertIn(reason, json.loads(p.stderr)["error"])

    def test_python_errors(self):
        with self.assertRaisesRegex(rumbal.RumbalError, "productivity"):
            rumbal.run(dict(case("well"), productivity_m3_s_pa=-1.0), binary=BIN)
        with self.assertRaises(ValueError):
            rumbal.run(dict(case("lift"), rate_m3_s=math.nan), binary=BIN)

    def test_history_forecast_round_trip(self):
        model = case("gas")
        rows = rumbal.run(model, binary=BIN)["rows"]
        history = dict(kind="gas_history", schema_version=1, z=model["z"], observations=[
            {key: row[key] for key in ("cumulative_production_sm3", "pressure_pa")}
            for row in rows[1:]
        ])
        fit = rumbal.run(history, binary=BIN)
        self.assertAlmostEqual(fit["estimated_initial_gas_sm3"] / model["initial_gas_sm3"], 1, places=13)

    def test_network_matches_standalone_well_and_tubing(self):
        network = case("network")
        well = case("well")
        network["schedule"] = []
        network["nodes"] = [n for n in network["nodes"] if n["id"] in {"west", "separator"}]
        producer = next(link for link in network["links"] if link["id"] == "W1")
        producer["to"] = "separator"
        network["links"] = [producer]
        for outlet in (2e6, 8e6, 9e6):
            network["nodes"][-1]["model"]["pressure_pa"] = well["outlet_pressure_pa"] = outlet
            state = rumbal.run(network, binary=BIN)["states"][0]
            point = rumbal.run(well, binary=BIN)
            self.assertAlmostEqual(state["rates_m3_s"]["W1"], point["rate_m3_s"], delta=1e-13)
            self.assertAlmostEqual(state["producer_bhp_pa"]["W1"], point["bottomhole_pressure_pa"], delta=1e-6)
            lift = dict(case("lift"), rate_m3_s=point["rate_m3_s"], outlet_pressure_pa=outlet)
            required = rumbal.run(lift, binary=BIN)["inlet_pressure_pa"]
            self.assertAlmostEqual(required, point["required_lift_pressure_pa"], delta=1e-6)
