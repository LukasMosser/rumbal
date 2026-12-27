"""Volve joint calibration checks. Normal discovery needs no external data or SciPy."""

from copy import deepcopy
from datetime import date
import os
from pathlib import Path
import unittest

from bench.volve import joint
from bench.volve.workbook import Row


class JointHistory(unittest.TestCase):
    def example(self):
        well = "15/9-F-12"
        day = date(2012, 2, 28)
        leap = date(2012, 2, 29)
        start = date(2012, 3, 1)
        end = date(2012, 3, 2)
        data = [
            Row(day, well, True, 24, 80.0, 20.0, 8000.0, None, 250.0, 50.0),
            Row(leap, well, True, 12, 30.0, 10.0, 3000.0, None, 100.0, 60.0),
            Row(day, "I", False, 24, None, None, None, 100.0, None, 45.0),
            Row(leap, "I", False, 24, None, None, None, 100.0, None, 45.0),
            Row(start, well, True, 24, 10.0, 90.0, 1100.0, None, 225.0, 35.0),
        ]
        mapping = {(well, True): "F12", ("I", False): "F12"}
        return joint.intervals(data, mapping, [day, start, end])

    def test_calendar_volume_and_multiwell_exposure(self):
        early, late = self.example()
        group = early["groups"]["F12"]
        self.assertEqual(group["exposure"], 0.75)
        self.assertEqual(group["gauges"], [250.0])
        self.assertAlmostEqual(group["injection"], 98.5)
        self.assertEqual((group["oil"], group["water"]), (55.0, 15.0))
        self.assertEqual(late["groups"]["F12"]["oil"], 10.0)

    def test_liquid_control_has_no_access_to_observed_split_gas_or_pressure(self):
        steps = self.example()
        base = dict(
            connections=[],
            relperm=dict(water_oil=[dict(s=0.1, kr=0.0, kro=1.0), dict(s=0.9, kr=0.7, kro=0.0)]),
        )
        params = dict.fromkeys(joint.bounds(base), 1.0)
        liquid = joint.model(base, steps, params)
        oil = joint.model(base, steps, params, "oil_rate")
        p = liquid["schedule"][0]["controls"][0]["producer"]
        self.assertEqual(p["control"]["type"], "liquid_rate")
        self.assertAlmostEqual(p["control"]["rate_sm3_s"] * 86400.0, 70.0)
        self.assertAlmostEqual(p["connection_m3"] / joint.WI, 0.75)
        changed = deepcopy(steps)
        changed[0]["groups"]["F12"].update(oil=10.0, water=60.0, gas=1.0, gauges=[10.0])
        changed[0]["pressure"] = {"field": 1.0}
        self.assertEqual(joint.model(base, changed, params), liquid)
        self.assertNotEqual(joint.model(base, changed, params, "oil_rate"), oil)

    def test_curve_endpoints_and_chronological_split(self):
        curve = [
            dict(s=0.2, kr=0.0, kro=1.0),
            dict(s=0.5, kr=0.35, kro=0.4),
            dict(s=0.8, kr=0.7, kro=0.0),
        ]
        altered = joint.curve(curve, 2.0, 0.5)
        self.assertEqual([curve[0], curve[-1]], [altered[0], altered[-1]])
        self.assertAlmostEqual(altered[1]["kr"], 0.175)
        self.assertAlmostEqual(altered[1]["kro"] ** 2, 0.4)
        steps = [dict(date="2012-12-31"), dict(date="2013-01-01")]
        self.assertEqual(joint.train(steps), steps[:1])
        with self.assertRaises(ValueError):
            joint.train(steps[::-1])

    def test_missing_baseline_does_not_shorten_fitted_evaluation(self):
        rows = [
            dict(
                date="2013-01-01",
                tank="field",
                period="late",
                metric="pressure_bar",
                observed=300.0,
                baseline=380.0,
                fitted=310.0,
            ),
            dict(
                date="2014-01-01",
                tank="field",
                period="late",
                metric="pressure_bar",
                observed=315.0,
                baseline=None,
                fitted=365.0,
            ),
        ]
        results = joint.analyze(rows)["late"]
        self.assertEqual(results["paired_fitted"]["pressure_bar.field"]["mae"], 10.0)
        self.assertEqual(results["fitted"]["pressure_bar.field"]["mae"], 30.0)
        self.assertEqual(results["baseline"]["pressure_bar.field"]["n"], 1)

    @unittest.skipUnless(
        all(
            os.getenv(k)
            for k in ("VOLVE_CONNECTED", "VOLVE_UPSCALED", "VOLVE_XLSX", "VOLVE_JOINT", "RUMBAL_BIN")
        ),
        "Set paths for joint replay",
    )
    def test_replay_both_fits_against_all_saved_observations(self):
        args = [Path(os.environ[k]) for k in ("VOLVE_CONNECTED", "VOLVE_UPSCALED", "VOLVE_XLSX")]
        base, steps, offsets = joint.load(*args)
        out = Path(os.environ["VOLVE_JOINT"])
        self.assertEqual(len(joint.train(steps)), 191)
        for folder in (out, out / "oil"):
            result = joint.read(folder, "summary.json")
            model = joint.model(base, steps, result["parameters"], result["mode"])
            self.assertEqual(model, joint.read(folder, "fitted.json"))
            report = joint.rumbal.run(model)
            predictions = joint.predictions(steps, report, offsets)
            controls, summary = joint.diagnostics(steps, report, result["mode"])
            self.assertEqual(summary["intervals"], 339)
            self.assertEqual(len(controls), 691)
            saved = joint.table(folder / "series.csv")
            for (i, tank, metric, observed), row in zip(joint.observations(steps), saved, strict=True):
                self.assertEqual(
                    (steps[i]["date"], tank, metric), (row["date"], row["tank"], row["metric"])
                )
                self.assertAlmostEqual(observed, float(row["observed"]))
                self.assertAlmostEqual(predictions[i, tank, metric], float(row["fitted"]), delta=1e-6)
