"""Nonlinear inverse problem with the ordinary CLI interface."""
import copy
import json
from pathlib import Path
import unittest
import rumbal

ROOT = Path(__file__).resolve().parents[1]


def example(name):
    return json.loads((ROOT / "examples" / (name + ".json")).read_text())


class HistoryTests(unittest.TestCase):
    def test_calibrate_pore_volume_from_an_early_pressure_and_water_saturation(self):
        model = example("black_oil")
        known = rumbal.run(model)["states"]
        initial = copy.deepcopy(model)
        initial["rock"]["pore_volume_m3"] = 2220.
        fit = dict(
            kind="history_match", schema_version=1, model=initial,
            parameters=[dict(path="/rock/pore_volume_m3", lower=1850., upper=2500.)],
            observations=[
                dict(path="/states/3/pressure_pa", measured=known[3]["pressure_pa"], sigma=1e4),
                dict(path="/states/4/sw", measured=known[4]["sw"], sigma=.001),
                dict(path="/states/8/sg", measured=known[8]["sg"], sigma=.001, holdout=True),
            ],
            forecasts=["/states/9/pressure_pa"],
        )
        original = copy.deepcopy(fit)
        self.assertTrue(rumbal.validate(fit)["valid"])
        result = rumbal.run(fit)
        self.assertEqual(fit, original)
        self.assertTrue(result["converged"])
        self.assertEqual(result["data_rank"], 1)
        self.assertAlmostEqual(result["fitted_model"]["rock"]["pore_volume_m3"], 2000., places=3)
        self.assertLess(result["holdout_chi_square"], 1e-8)
        self.assertGreater(result["forecasts"][0]["standard_error"], 0)
        self.assertAlmostEqual(result["forecasts"][0]["predicted"], known[9]["pressure_pa"], delta=1.)
        self.assertAlmostEqual(rumbal.run(result["fitted_model"])["states"][-1]["pressure_pa"], 15e6, delta=1.)

    def test_bad_output_path_is_rejected_by_both_commands(self):
        case = example("history_match")
        case["forecasts"] = ["/rows/0/temperature_k"]
        for command in (rumbal.validate, rumbal.run):
            with self.assertRaisesRegex(rumbal.RumbalError, "temperature_k"):
                command(case)
