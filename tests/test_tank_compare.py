"""A hand-balanced FIELD/SI pair plus an opt-in test of every actual deck."""
import csv
import json
import math
import os
import subprocess
import unittest
from unittest.mock import patch

from bench.tank import compare


class ComparatorTests(unittest.TestCase):
    def setUp(self):
        # Reference volume = 1000 bbl. Produce 50 STB oil and 50 Mscf gas,
        # inject 150 STB water. At Bg = 2 bbl/Mscf there is no net voidage.
        stb = 0.158987294928
        mscf = 28.316846592
        p = 3000 * 6894.757293168
        unit = dict(reference_pressure_pa=p, compressibility_pa_inv=0.0)

        def pvt(model, b):
            return dict(model=model, points=[dict(pressure_pa=q, b=b) for q in (p / 2, 2 * p)])

        self.case = {
            "rock": dict(**unit, pore_volume_m3=1000 * stb),
            "pvt": dict(oil=pvt("dead", 1), gas=pvt("dry", 2 * stb / mscf), water=dict(**unit, b=1)),
            "initial": dict(pressure_pa=p, sw=0.3, sg=0.2, rs=0, rv=0),
            "schedule": [dict(duration_s=86400, steps=1)],
        }

        def components(o, w, g):
            return dict(oil=o * stb, water=w * stb, gas=g * mscf)

        self.states = [
            dict(time_s=0, inventory_sm3=components(500, 300, 100)),
            dict(time_s=86400, phase="both", pressure_pa=p, so=0.45, sw=0.45, sg=0.1, rs=0, rv=0,
                 inventory_sm3=components(450, 450, 50), produced_sm3=components(50, 0, 50),
                 injected_sm3=components(0, 150, 0), balance_error_sm3=components(0, 0, 0),
                 step_error_sm3=components(0, 0, 0)),
        ]
        self.rows = [dict(day=1, BPR_1=3000, BOSAT_1=0.45, BWSAT_1=0.45, BGSAT_1=0.1,
                          BRS_1=0, BRV_1=0, FOPT=50, FWPT=0, FGPT=50, FWIT=150, FGIT=0)]
        self.errors = [[0, 0, 0]]

    def compare(self):
        observations = [compare.darcy_state(row) for row in self.rows]
        return compare.compare("synthetic", self.case, self.states, observations, self.errors)

    def test_field_to_si_and_normalization(self):
        pairs, summary = self.compare()
        self.assertEqual(summary["failed_steps"], 0)
        self.assertAlmostEqual(pairs[0]["darcy_gas_inventory_sm3"], 50 * 28.316846592)
        self.errors[0][1] = -1e-9
        pair = self.compare()[0][0]
        self.assertAlmostEqual(pair["darcy_water_balance_sm3"], -1e-9 * 450 * 0.158987294928, places=15)

    def test_pressure_saturation_transfer_and_balance_disagreements(self):
        self.rows[0].update(BPR_1=3001, BWSAT_1=0.449, FWIT=140)
        self.errors[0][2] = 1e-6
        pairs, summary = self.compare()
        self.assertEqual(summary["failed_steps"], 1)
        for key in ("pressure_pa", "saturation", "relative_injected", "darcy_relative_balance"):
            self.assertIn(key, pairs[0]["failures"].split())

    def test_catches_consistently_reported_but_nonconserving_tank(self):
        self.states[1]["inventory_sm3"]["oil"] += 0.01
        with self.assertRaisesRegex(ValueError, "inconsistent oil ledger"):
            self.compare()
        self.states[1]["balance_error_sm3"]["oil"] += 0.01
        with self.assertRaisesRegex(ValueError, "inconsistent interval oil ledger"):
            self.compare()
        self.states[1]["step_error_sm3"]["oil"] += 0.01
        self.assertIn("rumbal_relative_balance", self.compare()[0][0]["failures"])

    def test_missing_nonfinite_and_misaligned_samples(self):
        self.rows[0]["day"] = 2
        with self.assertRaisesRegex(ValueError, "time mismatch"):
            self.compare()
        self.rows[0].update(day=1, BPR_1=math.nan)
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            self.compare()
        self.rows.clear()
        with self.assertRaisesRegex(ValueError, "unmatched"):
            self.compare()

    def test_rejects_hidden_substeps(self):
        stats = dict(active_cells=1, report_steps=1, accepted_steps=2, rejected_steps=1)
        result = subprocess.CompletedProcess([], 0, "day\n1\n", json.dumps(stats))
        with patch.object(compare, "run", return_value=result), self.assertRaisesRegex(
            ValueError, "accepted step per report"
        ):
            compare.darcy_run("darcy", "test.DATA", 1)

    def test_replay_must_match_full_history(self):
        deck = compare.HERE / "cases" / "dead_oil.DATA"
        count = deck.read_text().count("TSTEP")
        replies = [([{"day": 1}] * count, [0] * 3), ([{"day": 2}], [0] * 3)]
        with patch.object(compare, "darcy_run", side_effect=replies), self.assertRaisesRegex(
            ValueError, "prefix diverged"
        ):
            compare.darcy_history("darcy", deck)


@unittest.skipUnless(os.environ.get("RUMBAL_BIN"), "set RUMBAL_BIN to test against saved Darcy runs")
class SavedTests(unittest.TestCase):
    def test_saved_darcy_history(self):
        # Keep this independent of the saved Rumbal columns. Recompute each
        # Rumbal case and the Darcy component ledger from the native residuals.
        root = compare.HERE
        with (root / "results" / "timesteps.csv").open(newline="") as stream:
            saved = list(csv.DictReader(stream))
        names = {p.stem for p in (root / "cases").glob("*.json")}
        self.assertTrue(names)
        self.assertEqual(names, {p.stem for p in (root / "cases").glob("*.DATA")})
        self.assertEqual(names, {row["case"] for row in saved})
        for name in sorted(names):
            with self.subTest(name=name):
                case, states = compare.run_case(os.environ["RUMBAL_BIN"], root / "cases" / f"{name}.json")
                case_rows = [row for row in saved if row["case"] == name]
                expected = sum(period["steps"] for period in case["schedule"])
                self.assertEqual([int(row["step"]) for row in case_rows], list(range(1, expected + 1)))
                observations, errors = [], []
                for row in case_rows:
                    d = {key: float(row[f"darcy_{key}"]) for key in ("pressure_pa", "so", "sw", "sg", "rs", "rv")}
                    d["time_s"] = float(row["time_s"])
                    d["bhp_pa"] = float(row["darcy_bhp_pa"]) if row["darcy_bhp_pa"] else None
                    for key in ("produced_sm3", "injected_sm3"):
                        d[key] = {c: float(row[f"darcy_{c}_{key}"]) for c, *_ in compare.COMPONENTS}
                    errors.append([float(row[f"darcy_{c}_relative_balance"]) for c, *_ in compare.COMPONENTS])
                    observations.append(d)
                pairs, summary = compare.compare(name, case, states, observations, errors)
                self.assertEqual(summary["failed_steps"], 0, summary)
                for pair, row in zip(pairs, case_rows, strict=True):
                    for c, *_ in compare.COMPONENTS:
                        for field in ("inventory_sm3", "balance_sm3", "step_balance_sm3"):
                            key = f"darcy_{c}_{field}"
                            self.assertTrue(math.isclose(pair[key], float(row[key]), rel_tol=1e-12,
                                                         abs_tol=1e-9), (name, row["step"], key))


@unittest.skipUnless(os.environ.get("RUMBAL_BIN") and os.environ.get("DARCY_BIN"),
                     "set RUMBAL_BIN and DARCY_BIN for the paired single-cell suite")
class LiveTests(unittest.TestCase):
    def test_all_decks(self):
        pairs, summary = compare.suite(os.environ["RUMBAL_BIN"], os.environ["DARCY_BIN"])
        self.assertEqual({p["case"] for p in pairs}, {f.stem for f in (compare.HERE / "cases").glob("*.DATA")})
        self.assertEqual(summary["failed_steps"], 0, [
            (p["case"], p["step"], p["failures"]) for p in pairs if p["failures"]
        ])
