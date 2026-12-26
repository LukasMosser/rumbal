"""Native CPU replay of exact, single-completion optimizer policies."""
from copy import deepcopy
import json
import os
from pathlib import Path
import subprocess
import sys
import unittest

from bench.native import cases
from examples import native_optimizer as replay

ROOT = Path(__file__).resolve().parents[1]


class ReplayTests(unittest.TestCase):
    def test_incompatible_controls_are_rejected_before_replay(self):
        surface, _, tank, _ = cases.build("waterflood")
        selected = deepcopy(tank["schedule"])
        for period in selected:
            period.setdefault("shut_wells", [])
        selected[0]["controls"][0]["injection_sm3_s"]["water"] *= 1.1
        with self.assertRaisesRegex(ValueError, "modified tank controls"):
            replay.replay_schedule(surface, tank, selected)
        for name in cases.VERTICAL:
            self.assertEqual(replay.replay(name)["status"], "unsupported")

    def test_independent_native_limit_and_cash_checks(self):
        def amounts(water):
            return dict(oil=0.0, water=water, gas=0.0)

        schedule = [dict(duration_s=1, steps=1, separator_pressure_pa=3e6, shut_wells=[])]
        target = dict(time_s=1, dt_s=1, net_cash=-8, discounted_cash=-8,
                      violations=[], export_sm3_s=amounts(0), injection_sm3_s=amounts(1))
        forecast = dict(steps=[target], npv=-8, exported_sm3=amounts(0), injected_sm3=amounts(1))
        # A BHP-limited injector delivers half the requested amount. Even if the
        # native call succeeds, its cash flow and final ledger must fail the audit.
        separator = dict(pressure_pa=3e6, feed_sm3_s=amounts(0), local_phase_rates_m3_s=dict(gas=0.2))
        row = dict(time_s=1, dt_s=1, exported_sm3=amounts(0), injected_sm3=amounts(0.5),
                   gathering=dict(separator=separator))
        result = replay.audit_cash(schedule, forecast, [row],
                                   dict(replay.ECONOMICS, discount_rate_year_inv=0), replay.BOUNDS)
        self.assertEqual(result["native_npv"], -4)
        period = result["periods"][0]
        self.assertEqual(period["status"], "mismatch")
        checks = {issue.get("constraint") for issue in period["issues"]}
        self.assertTrue({"cash_flow", "injected_sm3", "max_separator_gas_m3_s"} <= checks)
        row["time_s"] = 2
        with self.assertRaisesRegex(ValueError, "unmatched time"):
            replay.audit_cash(schedule, forecast, [row], replay.ECONOMICS, replay.BOUNDS)

    @unittest.skipUnless(os.environ.get("RUMBAL_DARCY_BIN") and os.environ.get("RUMBAL_BIN"),
                         "set RUMBAL_BIN and RUMBAL_DARCY_BIN for native optimizer replay")
    def test_all_native_fixtures(self):
        result = subprocess.run([sys.executable, str(ROOT / "examples/native_optimizer.py")],
                                text=True, capture_output=True, timeout=240)
        self.assertEqual(result.returncode, 0, result.stderr or result.stdout)
        report = json.loads(result.stdout)
        self.assertEqual(report["backend"], "cpu")
        by_name = {row["case"]: row for row in report["cases"]}
        self.assertEqual(set(by_name), set(cases.NAMES))
        replayed = []
        for name, row in by_name.items():
            with self.subTest(name=name):
                if name in cases.VERTICAL:
                    self.assertEqual(row["status"], "unsupported")
                    continue
                self.assertEqual(row["status"], "passed")
                self.assertTrue(row["physics"]["passed"])
                self.assertTrue(all(p["status"] == "passed" for p in row["periods"]))
                last = row["periods"][-1]
                self.assertEqual(last["through_step"], row["accepted_steps"])
                self.assertEqual(last["exported_sm3"], row["native_exported_sm3"])
                self.assertEqual(last["injected_sm3"], row["native_injected_sm3"])
                self.assertEqual(last["cumulative_native_npv"], row["native_npv"])
                replayed.append(row)
        self.assertEqual(len(replayed), 14)
        self.assertEqual(sum(r["accepted_steps"] for r in replayed), 77)
        self.assertEqual(sum(len(r["periods"]) for r in replayed), 35)
        self.assertEqual(by_name["dual_injection"]["choices"]["operation"], "lower")
        self.assertGreater(by_name["producer_controls"]["infeasible"], 0)
