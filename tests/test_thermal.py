"""Check the ordinary Python and CLI paths, including measured-data regressions."""
import json
import os
from pathlib import Path
import unittest

from bench.validation import inclined
import rumbal

ROOT = Path(__file__).resolve().parents[1]


class ThermalTests(unittest.TestCase):
    def test_heat_balance_and_backward_compatibility(self):
        case = json.loads((ROOT / "examples/thermal_lift.json").read_text())
        rumbal.validate(case)
        result = rumbal.run(case)
        self.assertAlmostEqual(result["heat_balance"]["outlet_temperature_k"], 315.695562864, places=7)
        self.assertAlmostEqual(result["profile"][0]["temperature_k"], 345.0)
        self.assertLess(abs(result["heat_balance"]["residual_w"]), 1e-7)
        del case["thermal"]
        isothermal = rumbal.run(case)
        self.assertNotIn("heat_balance", isothermal)
        self.assertNotIn("temperature_k", isothermal["profile"][0])
        self.assertNotEqual(result["inlet_pressure_pa"], isothermal["inlet_pressure_pa"])

    def test_invalid_coefficient(self):
        case = json.loads((ROOT / "examples/thermal_lift.json").read_text())
        case["thermal"]["heat_transfer_w_m2_k"] = -1
        for command in (rumbal.run, rumbal.validate):
            with self.assertRaisesRegex(rumbal.RumbalError, "heat_transfer"):
                command(case)

    def test_air_water_screen(self):
        data = inclined.calculate(os.environ.get("RUMBAL_BIN"))
        self.assertEqual(data, (inclined.HERE / "inclined.csv").read_text())
