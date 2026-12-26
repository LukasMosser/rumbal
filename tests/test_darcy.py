"""Darcy report contract and opt-in integration with the real simulators."""

import math
import os
from pathlib import Path
import unittest

from rumbal import darcy


TEMPLATE = Path(__file__).resolve().parents[1] / "examples/darcy/dead_oil.DATA.in"
HEADER = "day,FOPR,FGPR,FWPR,FGIR,FWIR,FPR,FOPT,FGPT,FGIT,FWPT,FWIT,WBHP_P1"
ROW = "1,100,0,0,0,0,2025,100,0,0,0,0,2000"
STATS = {"active_cells": 1, "accepted_steps": 1, "inventory_error": [0, 0, 0]}


def reference_rate(outlet_psia):
    """Eliminate reservoir pressure. Solve in rate with fixed-point friction."""
    density = 50 * 0.45359237 / 0.3048**3
    pv0 = 1e7 * 0.3048**3
    low, high = 0.0, 0.02
    for _ in range(60):
        q = (low + high) / 2
        withdrawal = q * 86400
        x = -2 * withdrawal / pv0 / (1 + math.sqrt(1 - 2 * withdrawal / pv0))
        bhp = 3000 + x / 8e-6 - withdrawal / 0.158987294928 / 4
        velocity = 4 * q / (math.pi * 0.07**2)
        re = density * velocity * 0.07 / 0.001
        if re < 4000:
            raise ValueError("reference friction law requires turbulent flow")
        f = 0.02
        for _ in range(20):
            arg = 45e-6 / (3.7 * 0.07) + 2.51 / (re * math.sqrt(f))
            f = (-2 * math.log10(arg)) ** -2
        lift_pa = density * 1524 * (9.80665 + f * velocity**2 / (2 * 0.07))
        if (bhp - outlet_psia) * 6894.757293168 > lift_pa:
            low = q
        else:
            high = q
    return (high + low) / 2


class ReportTests(unittest.TestCase):
    def test_reference_rates(self):
        self.assertAlmostEqual(reference_rate(200), 0.0057650601349, delta=1e-13)
        self.assertAlmostEqual(reference_rate(500), 0.0041968319254, delta=1e-13)

    def test_field_units(self):
        result = darcy._report(f"{HEADER}\n{ROW}", STATS, 2000 * 6894.757293168)
        self.assertAlmostEqual(result["volume_produced_m3"], 15.8987294928)
        self.assertAlmostEqual(result["rate_m3_s"], 15.8987294928 / 86400, places=13)
        self.assertAlmostEqual(result["bottomhole_pressure_pa"], 13789514.586336, places=5)

    def test_reject_unsupported_results(self):
        for csv, stats in (
            (f"{HEADER},WBHP_P2\n{ROW},2100", STATS),
            (f"{HEADER}\n{ROW}\n{ROW}", STATS),
            (f"{HEADER}\n{ROW}", {**STATS, "accepted_steps": 2}),
            (f"{HEADER}\n{ROW}", {**STATS, "inventory_error": [1e-4, 0, 0]}),
            (f"{HEADER}\n{ROW.replace('100,0', '100,1')}", STATS),
            (f"{HEADER}\n{ROW.replace('2025,100', '2025,95')}", STATS),
            (f"{HEADER}\n{ROW.replace('2000', '2100')}", STATS),
            (f"{HEADER}\n{ROW.replace('2025', 'NaN')}", STATS),
        ):
            with self.subTest(csv=csv, stats=stats), self.assertRaises(ValueError):
                darcy._report(csv, stats, 2000 * darcy.PSI_PA)


@unittest.skipUnless(
    os.environ.get("DARCY_BIN") and os.environ.get("RUMBAL_BIN"),
    "set DARCY_BIN and RUMBAL_BIN to exercise the coupled benchmark",
)
class CouplingTests(unittest.TestCase):
    def solve(self, outlet_psia):
        return darcy.solve_example(TEMPLATE, outlet_pressure_pa=outlet_psia * darcy.PSI_PA)

    def test_coupled_step(self):
        low, high = self.solve(200), self.solve(500)
        self.assertLess(high["rate_m3_s"], low["rate_m3_s"])
        # Independent rate-space reference values and tolerances in docs/darcy.md.
        for report, reference in ((low, reference_rate(200)), (high, reference_rate(500))):
            self.assertLessEqual(abs(report["pressure_residual_pa"]), 1.0)
            self.assertAlmostEqual(report["rate_m3_s"], reference, delta=1.2e-9)
            p = report["reservoir_pressure_pa"] / darcy.PSI_PA
            bhp = report["bottomhole_pressure_pa"] / darcy.PSI_PA
            # Single cell with unit mobility and a 4 STB/day/psi completion.
            rate = report["rate_m3_s"] * 86400 / 0.158987294928
            self.assertGreater(rate, 0)
            self.assertAlmostEqual(rate, 4 * (p - bhp), delta=1e-7)
            static = report["outlet_pressure_pa"] / darcy.PSI_PA + 50 * 5000 / 144
            self.assertGreater(bhp, static)
            # Recover the one-day withdrawal independently from the rock law.
            x = 8e-6 * (p - 3000)
            pv0 = 1000 * 1000 * 50 * 0.2 * 0.3048**3
            expected = -pv0 * x * (1 + 0.5 * x)
            self.assertAlmostEqual(report["volume_produced_m3"], expected, delta=4e-6)

    def test_infeasible_backpressure(self):
        with self.assertRaisesRegex(ValueError, "no flowing pressure bracket"):
            self.solve(1500)

    def test_exact_static_limit(self):
        result = self.solve(3000 - 50 * 5000 / 144)
        self.assertEqual(result["rate_m3_s"], 0)
        self.assertAlmostEqual(result["pressure_residual_pa"], 0, delta=1e-6)
