"""Regression tests for coupled forecasts and for the comparisons themselves."""
import contextlib
import copy
import csv
import io
import json
import math
import os
from pathlib import Path
import tempfile
import unittest

from bench.production import compare as cmp, report

BIN = os.environ.get("RUMBAL_BIN")
DARCY = os.environ.get("DARCY_BIN")


@unittest.skipUnless(BIN, "set RUMBAL_BIN for production verification")
class IntegratedTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.name = "shared_manifold"
        cls.case = json.loads((cmp.HERE / "cases" / f"{cls.name}.json").read_text())
        cls.actual = cmp.run(cls.case, binary=BIN)
        cls.reference = json.loads((cmp.HERE / "results/reference.json").read_text())[cls.name]

    def verify(self, r, d):
        tables = {k: [] for k in cmp.TABLES}
        return cmp.compare(self.name, self.case, r, d, tables)

    def test_recorded_results_and_fresh_rumbal(self):
        saved = cmp.HERE / "results"
        with tempfile.TemporaryDirectory() as directory, contextlib.redirect_stdout(io.StringIO()):
            current = Path(directory)
            summary = cmp.benchmark(current, BIN, None, saved=True)
            self.assertTrue(summary["passed"], summary)
            self.assertEqual(summary["rows"], dict(field=51, wells=76, tanks=125, ports=153, links=203))
            self.assertEqual(report.load(current)["rows"], report.load(saved)["rows"])
            for table in cmp.TABLES:
                with (current / f"{table}.csv").open() as a, (saved / f"{table}.csv").open() as b:
                    for new, old in zip(csv.DictReader(a), csv.DictReader(b), strict=True):
                        self.assertEqual(new.keys(), old.keys())
                        for k, v in new.items():
                            if k.startswith("darcy_") and v:
                                self.assertTrue(math.isclose(float(v), float(old[k]), rel_tol=1e-11,
                                                             abs_tol=1e-12), (table, k, v, old[k]))
                            elif not k.startswith("rumbal_"):
                                self.assertEqual(v, old[k])

    @unittest.skipUnless(DARCY, "set DARCY_BIN to rerun all coupled decks")
    def test_independent_live_forecasts(self):
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()):
            result = cmp.benchmark(Path(d), BIN, DARCY)
            self.assertTrue(result["passed"], result)
            self.assertEqual(result["source"], "live")
            self.assertEqual(len(report.load(Path(d))["cases"]), len(cmp.DESIGNS))

    def test_diagnostics_reject_corrupted_results(self):
        tests = [
            ("darcy", ("links", 0, "inlet_pressure_pa"), 0.03, "coupling_pa"),
            ("darcy", ("links", 1, "gravity_pa"), 0.03, "pipe_pa"),
            ("darcy", ("separator", "oil_sm3_s", "gas"), 0.01, "relative_rate"),
            ("darcy", ("inventory_error", "oil"), 1e-5, "darcy_balance"),
            ("darcy", ("tanks", 1, "sg"), 1e-6, "saturation"),
            ("darcy", ("rates_sm3_s", "P1", "oil"), 1e-4, "darcy_cell_balance"),
            ("rumbal", ("reservoir", "tanks", 0, "step_error_sm3", "oil"), 10., "rumbal_cell_step_balance"),
            ("rumbal", ("reservoir", "inventory_sm3", "gas"), 100., "rumbal_balance"),
            ("rumbal", ("reservoir", "connections", 0, "rate_sm3_s", "oil"), 1., "relative_rate"),
            ("rumbal", ("reservoir", "tanks", 0, "production_sm3_s", "oil"), 1., "relative_rate"),
            ("rumbal", ("exported_sm3", "oil"), 1., "relative_export"),
        ]
        for engine, path, change, metric in tests:
            with self.subTest(engine=engine, path=path):
                r, d = copy.deepcopy(self.actual), copy.deepcopy(self.reference)
                obj = (d if engine == "darcy" else r["states"])[2]
                for key in path[:-1]:
                    obj = obj[key]
                obj[path[-1]] += change
                result = self.verify(r, d)
                self.assertFalse(result["passed"])
                self.assertGreater(result["maxima"][metric], cmp.LIMITS[metric])

    def test_fail_closed_on_misalignment(self):
        for path, value in ((("time_s",), 0), (("tanks", 0, "id"), "wrong"),
                            (("links", 0, "to"), "wrong"), (("bhp_pa", "P1"), math.nan)):
            d = copy.deepcopy(self.reference)
            obj = d[0]
            for k in path[:-1]:
                obj = obj[k]
            obj[path[-1]] = value
            with self.assertRaises(ValueError):
                self.verify(self.actual, d)
        with self.assertRaises(ValueError):
            self.verify(self.actual, self.reference[:-1])
