"""Native well controls, component ledgers and independent reservoir regression."""
import contextlib
import copy
import csv
import io
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from bench.native import cases, compare as cmp

BIN = os.environ.get("RUMBAL_BIN")
NATIVE = os.environ.get("RUMBAL_DARCY_BIN")
BACKEND = os.environ.get("RUMBAL_BACKEND", "cpu")
RESULTS = cmp.HERE / "results"


class AllocationTests(unittest.TestCase):
    def test_invert_two_zone_injectivity_with_unequal_pressures(self):
        # Water-only rock at unit mobility and formation factor. An explicit
        # connection factor of 1e-9 m³ yields 1e-9 standard m³ per Pa s.
        _, _, model, _ = cases.build("vertical_flood")
        grid = model["reservoir"]
        grid["pvt"]["water"].update(b=1., viscosity_pa_s=1., compressibility_pa_inv=0.,
                                    viscosibility_pa_inv=0.)
        w = cases.Well((1, 2), 1e-9/cases.WI_UNIT, "water", True)
        cells = [dict(pressure_pa=p, sw=1., sg=0., rs=0., rv=0.) for p in (12e6, 15e6)]
        heads = {1: 0., 2: 1e6}
        for rate, cap, pressure, q in ((.001, 17e6, 13e6, (.001, 0.)),
                                       (.006, 17e6, 16e6, (.004, .002)),
                                       (.006, 15e6, 15e6, (.003, .001))):
            ctrl = dict(control="rate", max_bhp_pa=cap, rate_sm3_s=rate)
            p, allocation = cmp.injection(grid, cells, w, ctrl, heads)
            self.assertAlmostEqual(p, pressure, delta=1e-7)
            for actual, expected in zip(allocation, q):
                self.assertAlmostEqual(actual, expected, delta=1e-15)

    def test_vertical_column_mass_density_changes_after_startup(self):
        _, _, model, wells = cases.build("vertical_lift")
        grid = model["reservoir"]
        well = wells["P1"]
        cold = cmp.column(grid, well, None)
        self.assertEqual(cold[1], 0.)
        self.assertAlmostEqual(cold[2], 113045.325, delta=.001)
        lower = dict(production_sm3_s=dict(oil=0., gas=1., water=0.))
        state = dict(reservoir=dict(tanks=[{}, lower]), perf_bhp={2: 5e6}, heads=cold)
        self.assertLess(cmp.column(grid, well, state)[2], cold[2]/10.)


@unittest.skipUnless(BIN, "set RUMBAL_BIN to run the native regression suite")
class NativeRegressionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.saved = json.loads((RESULTS / "reference.json").read_text())
        name = "vertical_flood"
        cls.case, _, cls.model, cls.wells = cases.build(name)
        cls.ref = cmp.reference(name, cls.case, cls.model, cls.wells, BIN)

    def audit(self, native):
        return cmp.Audit("vertical_flood", {k: [] for k in cmp.TABLES}).compare(
            self.case, self.model["reservoir"], self.wells, self.ref, native)

    def test_current_tank_solutions_against_recorded_native_results(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            path = Path(tmp)
            summary = cmp.benchmark(path, BIN, None, saved=True)
            self.assertTrue(summary["passed"], summary)
            self.assertEqual(summary["rows"], dict(steps=95, blocks=329, wells=188, completions=218))
            for table in cmp.TABLES:
                file = f"{table}.csv"
                with (path / file).open() as a, (RESULTS / file).open() as b:
                    for new, old in zip(csv.DictReader(a), csv.DictReader(b), strict=True):
                        self.assertEqual(new.keys(), old.keys())
                        for k, v in new.items():
                            if k.startswith("native_") and v:
                                self.assertTrue(math.isclose(float(v), float(old[k]), abs_tol=1e-12, rel_tol=1e-11),
                                                (table, k, v, old[k]))
                            elif k in ("case", "step", "block", "well", "mode", "role", "time_s", "dt_s"):
                                self.assertEqual(v, old[k])

    def test_native_rates_against_previous_field_deck_replay(self):
        # The old driver applied one BHP vector per schedule prefix and
        # reconstructed allocations from rounded block states. Native rates
        # and the freshly solved pressure vector should agree within that
        # measurement precision for the ten shared fixtures.
        old = json.loads((cmp.ROOT / "bench/production/results/reference.json").read_text())
        for name, history in old.items():
            with self.subTest(case=name):
                for new, prior in zip(self.saved[name]["states"], history, strict=True):
                    self.assertEqual(new["time_s"], prior["time_s"])
                    self.assertEqual(new["wells"].keys(), prior["rates_sm3_s"].keys())
                    for wid, well in new["wells"].items():
                        self.assertAlmostEqual(well["bhp_pa"], prior["bhp_pa"][wid], delta=.1)
                        for c, unit in cmp.UNITS.items():
                            q = prior["rates_sm3_s"][wid][c]
                            self.assertAlmostEqual(well["rate_sm3_s"][c], q,
                                                   delta=1e-6 * max(unit/cases.DAY, q))

    def test_revoked_drawdown_closes_only_affected_perforations(self):
        for i, s in enumerate(self.saved["selective_entry"]["states"]):
            producer = s["wells"]["P1"]["completions"]
            injector = s["wells"]["IW"]["completions"]
            self.assertGreater(producer[0]["rate_sm3_s"]["oil"], 0.)
            self.assertGreater(injector[1]["rate_sm3_s"]["water"], 0.)
            self.assertEqual(producer[1]["rate_sm3_s"]["oil"] > 0, i in (2, 3))
            self.assertEqual(injector[0]["rate_sm3_s"]["water"] > 0, i in (2, 3))

    def test_fixed_bhp_and_capped_injection_use_delivered_amount(self):
        for k, s in enumerate(self.saved["vertical_flood"]["states"]):
            well = s["wells"]["IW"]
            q = well["rate_sm3_s"]["water"] * cases.DAY/cases.STB
            if k < 2:
                self.assertAlmostEqual(q, 510, delta=1e-7)
                self.assertLess(well["bhp_pa"], 4300*cases.PSI)
            elif k < 4:
                self.assertAlmostEqual(well["bhp_pa"], 3700*cases.PSI, delta=.001)
            else:
                self.assertLess(q, 300)
                self.assertAlmostEqual(well["bhp_pa"], 3500*cases.PSI, delta=.001)
            self.assertAlmostEqual(well["volume_sm3"]["water"], .5*q*cases.STB)

    def test_schedule_switches_and_independent_phase_totals(self):
        for name in ("dual_injection", "alternating"):
            for step, s in enumerate(self.saved[name]["states"]):
                gas = s["wells"]["IG"]["rate_sm3_s"]
                water = s["wells"]["IW"]["rate_sm3_s"]
                self.assertEqual(gas["oil"] + gas["water"] + water["gas"] + water["oil"], 0.)
                self.assertEqual(gas["gas"] > 0., name == "dual_injection" or step in (2, 3))
                self.assertEqual(water["water"] > 0., name == "dual_injection" or step not in (2, 3))
                self.assertGreater(s["production_sm3_s"]["oil"], 0.)
        states = self.saved["producer_controls"]["states"]
        self.assertEqual(states[0]["modes"]["P1"], "bhp_limit")
        self.assertEqual(states[2]["modes"]["P2"], "shut")
        self.assertEqual(states[5]["production_sm3_s"], cmp.zeros())
        self.assertEqual(states[5]["exported_sm3"], states[4]["exported_sm3"])
        self.assertGreater(states[6]["production_sm3_s"]["oil"], 0.)

    def test_audit_detects_corruption_at_every_interface(self):
        for path, delta, metric in (
            (("wells", "IW", "completions", 1, "rate_sm3_s", "water"), .001, "relative_rate"),
            (("wells", "P1", "completions", 0, "volume_sm3", "oil"), .3, "relative_transfer"),
            (("wells", "P1", "completions", 1, "head_pa"), 5., "head_pa"),
            (("wells", "IW", "bhp_pa"), 5., "bhp_pa"),
            (("blocks", 1, "sw"), 1e-4, "saturation"),
            (("blocks", 2, "pressure_pa"), 10., "pressure_pa"),
            (("gathering", "separator", "oil_sm3_s", "oil"), .0001, "relative_transfer"),
            (("injected_sm3", "water"), 5., "relative_volume"),
            (("inventory_sm3", "water"), 1., "field_balance"),
            (("step_error_sm3", "water"), .5, "step_balance"),
        ):
            with self.subTest(path=path):
                d = copy.deepcopy(self.saved["vertical_flood"])
                obj = d["states"][2]
                for key in path[:-1]:
                    obj = obj[key]
                obj[path[-1]] += delta
                result = self.audit(d)
                self.assertFalse(result["passed"])
                self.assertIn(metric, result["worst_steps_outside_limits"])

    def test_field_totals_cannot_mask_wrong_completion_allocations(self):
        d = copy.deepcopy(self.saved["vertical_flood"])
        step = d["states"][0]
        a, b = step["wells"]["IW"]["completions"]
        for key in ("rate_sm3_s", "volume_sm3"):
            a[key], b[key] = b[key], a[key]
        result = self.audit(d)
        self.assertIn("cell_balance", result["worst_steps_outside_limits"])
        self.assertIn("relative_rate", result["worst_steps_outside_limits"])
        self.assertNotIn("field_balance", result["worst_steps_outside_limits"])

    def test_misalignment_and_nonfinite_results_fail_closed(self):
        for path, value in (
            (("time_s",), 0), (("blocks", 0, "block"), 4), (("wells", "IW", "injector"), False),
            (("wells", "IW", "completions", 1, "block"), 2), (("wells", "IW", "bhp_pa"), math.nan),
        ):
            with self.subTest(path=path):
                d = copy.deepcopy(self.saved["vertical_flood"])
                obj = d["states"][0]
                for key in path[:-1]:
                    obj = obj[key]
                obj[path[-1]] = value
                with self.assertRaises(ValueError):
                    self.audit(d)

    @unittest.skipUnless(NATIVE, "set RUMBAL_DARCY_BIN to rerun all native cases")
    def test_live_coupling(self):
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()):
            summary = cmp.benchmark(Path(d), BIN, NATIVE, BACKEND)
            self.assertTrue(summary["passed"], summary)
            self.assertEqual(summary["backend"], BACKEND)
            self.assertEqual(len(summary["cases"]), len(cases.NAMES))

    @unittest.skipUnless(NATIVE, "set RUMBAL_DARCY_BIN to check native input validation")
    def test_reject_missing_injector_and_wrong_datum_without_output(self):
        for issue in ("injection", "depth"):
            case = copy.deepcopy(self.case)
            if issue == "injection":
                case["schedule"][1].pop("injectors")
            else:
                case["network"]["links"][0]["pipe"]["rise_m"] -= 10.
            result = subprocess.run([NATIVE, "run", "-", cases.HERE / "vertical_flood.DATA", "--backend", BACKEND],
                                    text=True, input=json.dumps(case), capture_output=True, timeout=30)
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(result.stdout, "")
            self.assertTrue(result.stderr)
