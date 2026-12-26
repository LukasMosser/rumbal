"""Cell, face and field checks independent of the Rust computational paths."""
import csv
import json
import math
import os
import subprocess
import unittest
from unittest.mock import patch

from bench.connected import compare as cmp


def water(volume):
    return dict(oil=0, water=volume, gas=0)


class ConnectedComparatorTests(unittest.TestCase):
    def setUp(self):
        # A 100 m3 rock matrix with C=1e-7 /Pa referenced to 10 MPa. The
        # quadratic law takes water volumes (122,79) to (110.5,90.5) m3.
        # The endpoint pressure drop of 2 MPa drives 11.5 m3 in one day.
        self.case = json.loads((cmp.HERE / "cases" / "finite_aquifer.json").read_text())
        self.case["pvt"]["water"].update(b=1, viscosity_pa_s=0.001, compressibility_pa_inv=0,
                                         viscosibility_pa_inv=0)
        self.case["connections"][0]["transmissibility_m3"] = 11.5 * 0.001 / (86400 * 2e6)
        self.case["schedule"] = [dict(steps=1, duration_s=86400)]
        for t, p in zip(self.case["tanks"], (12e6, 1e7 * math.sqrt(0.58))):
            t["rock"] = dict(pore_volume_m3=100, reference_pressure_pa=1e7, compressibility_pa_inv=1e-7)
            t["initial"] = dict(pressure_pa=p, sw=1, sg=0, rs=0, rv=0)
            t["aquifer"] = True

        def cell(key, p):
            return dict(id=key, pressure_pa=p, so=0, sw=1, sg=0, rs=0, rv=0, bhp_pa=None)

        def book(volume):
            return dict(inventory_sm3=water(volume), produced_sm3=water(0), injected_sm3=water(0),
                        step_error_sm3=water(0), balance_error_sm3=water(0))

        self.observed = [dict(time_s=86400, tanks=[cell("T1", 11e6), cell("T2", 9e6)],
                              produced_sm3=water(0), injected_sm3=water(0), native_error=water(0))]
        edge = {"from": "T1", "to": "T2", "rate_sm3_s": water(11.5 / 86400), "transfer_sm3": water(11.5)}
        before = [dict(id="T1", **book(122)), dict(id="T2", **book(79))]
        after = [dict(**cell(key, p), **book(v), phase="water", active_control="prescribed",
                      net_inflow_sm3=water(dv)) for key, p, v, dv in
                 (("T1", 11e6, 110.5, -11.5), ("T2", 9e6, 90.5, 11.5))]
        self.states = [dict(time_s=0, tanks=before),
                       dict(time_s=86400, tanks=after, connections=[edge], **book(201))]

    def compare(self):
        return cmp.compare("water", self.case, self.states, self.observed)

    def test_two_cell_balance(self):
        tables, summary = self.compare()
        self.assertEqual(summary["failed_steps"], 0)
        self.assertAlmostEqual(tables["connections"][0]["darcy_water_transfer_sm3"], 11.5)
        self.assertAlmostEqual(tables["timesteps"][0]["darcy_water_net_inflow_sm3"], -11.5)
        self.assertAlmostEqual(tables["timesteps"][1]["darcy_water_inventory_sm3"], 90.5)
        self.assertAlmostEqual(tables["field"][0]["darcy_water_balance_sm3"], 0)

    def test_wrong_face_coefficient_cannot_hide_behind_field_closure(self):
        self.case["connections"][0]["transmissibility_m3"] *= 0.9
        tables, summary = self.compare()
        self.assertEqual(summary["failed_steps"], 1)
        self.assertFalse(tables["field"][0]["failures"])
        self.assertIn("relative_rate", tables["connections"][0]["failures"])
        self.assertIn("relative_transfer", tables["connections"][0]["failures"])
        for row in tables["timesteps"]:
            self.assertIn("darcy_relative_balance", row["failures"])
            self.assertIn("darcy_relative_step_balance", row["failures"])

    def test_altered_native_balance_and_cell_observations(self):
        self.observed[0]["tanks"][1].update(pressure_pa=9.2e6, so=0.01, sw=0.99)
        self.observed[0]["native_error"]["water"] = 0.001
        tables, summary = self.compare()
        self.assertEqual(summary["failed_steps"], 1)
        self.assertIn("darcy_field_relative_balance", tables["field"][0]["failures"])
        for key in ("pressure_pa", "saturation", "relative_inventory"):
            self.assertIn(key, tables["timesteps"][1]["failures"])

    def test_missing_and_misaligned_observations(self):
        self.observed[0]["time_s"] = 86401
        with self.assertRaisesRegex(ValueError, "time mismatch"):
            self.compare()
        self.observed[0]["tanks"].pop()
        with self.assertRaisesRegex(ValueError, "block order"):
            self.compare()

    def test_rumbal_must_book_each_face_in_both_tanks(self):
        self.states[1]["tanks"][0]["net_inflow_sm3"]["water"] = 0
        with self.assertRaisesRegex(ValueError, "net inflow"):
            self.compare()

    def test_multiple_source_locations_and_missing_native_cells(self):
        self.case["schedule"][0]["controls"] = [dict(tank=t, injection_sm3_s=water(1)) for t in ["T1", "T2"]]
        with self.assertRaisesRegex(ValueError, "multiple"):
            cmp.well_locations(self.case)
        stats = dict(active_cells=1, accepted_steps=1, rejected_steps=0, report_steps=1)
        result = subprocess.CompletedProcess([], 0, "day\n1\n", json.dumps(stats))
        with patch.object(cmp.single, "run", return_value=result):
            with self.assertRaisesRegex(ValueError, "2 active cells"):
                cmp.single.darcy_run("darcy", "case.DATA", 1, cells=2)


@unittest.skipUnless(os.environ.get("RUMBAL_BIN"), "set RUMBAL_BIN for saved communicating cases")
class ConnectedRegressionTests(unittest.TestCase):
    def test_replay_saved_darcy_cases(self):
        tables, summary = cmp.suite(os.environ["RUMBAL_BIN"])
        self.assertEqual(summary["failed_steps"], 0, summary)
        # Recalculate all Darcy-derived columns. The saved Rumbal columns are
        # ignored so the Rust code runs on every CI platform.
        for name, rows in tables.items():
            with (cmp.HERE / "results" / f"{name}.csv").open(newline="") as stream:
                for new, old in zip(rows, csv.DictReader(stream), strict=True):
                    for key, value in new.items():
                        if key.startswith("darcy_") and value is not None:
                            self.assertTrue(math.isclose(value, float(old[key]), abs_tol=1e-9, rel_tol=1e-11),
                                            (name, new["case"], new["step"], key))
                        elif not key.startswith("rumbal_") and not isinstance(value, float):
                            self.assertEqual("" if value is None else str(value), old[key])

    @unittest.skipUnless(os.environ.get("DARCY_BIN"), "set DARCY_BIN for live communicating cases")
    def test_fresh_native_decks(self):
        tables, summary = cmp.suite(os.environ["RUMBAL_BIN"], os.environ["DARCY_BIN"])
        self.assertEqual(summary["failed_steps"], 0, [row for rows in tables.values()
                                                      for row in rows if row["failures"]])
