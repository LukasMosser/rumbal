"""Test the Volve grouping and history controls independently of any network access."""
from datetime import date
from math import fsum
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from bench.volve import study, regions
from bench.volve.atlas import read, table


class RegionalCases(unittest.TestCase):
    def test_reported_errors_have_opposite_sign_to_storage_residual(self):
        zeros = dict.fromkeys(regions.COMP, 0.)
        start = dict(out=zeros, exported=zeros, inventory=dict(zeros, oil=100.), balance=zeros)
        end = dict(out=dict(zeros, oil=25.), exported=dict(zeros, oil=-12.),
                   inventory=dict(zeros, oil=81.), balance=dict(zeros, oil=6.))
        hist = [dict(date="2010-01-01", cells={1: start}), dict(date="2010-01-02", cells={1: end})]
        self.assertEqual(regions.audit_print(hist)["oil"]["signed_sm3"], 6.)
        end["exported"]["oil"] *= -1
        with self.assertRaisesRegex(ValueError, "regional oil balance"):
            regions.audit_print(hist)

    def test_fip_pairs_and_well_roles(self):
        self.assertEqual(sorted(i for g in regions.GROUPS.values() for i in g), list(range(1, 12)))
        pairs = [dict(fipnum_a=a, fipnum_b=b, trans_sum=1.)
                 for a, b in [(1, 3), (2, 1), (2, 6), (4, 5), (6, 7), (8, 9)]]
        regions.verify_edges(pairs)
        with self.assertRaisesRegex(ValueError, "topology"):
            regions.verify_edges(pairs[:-1])
        wells = {"I-X": dict(workbook="X", regions=[4]), "P-X": dict(workbook="X", regions=[2, 4])}
        self.assertEqual(regions.mapping(dict(wells=wells)), {("X", True): "F14", ("X", False): "F14"})
        wells["P-X"]["regions"].append(3)
        with self.assertRaisesRegex(ValueError, "unique"):
            regions.mapping(dict(wells=wells))

    def test_signed_net_flows_across_leap_day(self):
        dates = [dict(date=d) for d in ("2012-02-28", "2012-03-01", "2012-03-02")]
        assignment = {("X", True): "F14", ("X", False): "F14"}

        def row(d, producer=False, water=0., injection=0.):
            return SimpleNamespace(date=date.fromisoformat(d), well="X", producer=producer,
                                   oil=0., gas=0., water=water, injection=injection)

        rows = [row("2012-02-28", injection=100), row("2012-02-29", injection=200),
                row("2012-02-29", True, water=-2), row("2012-03-01", True, water=30)]
        model = dict(tanks=[dict(id=k) for k in regions.GROUPS])
        for adjusted, expected in [(False, 302), (True, 297)]:
            model["schedule"] = regions.workbook_schedule(rows, assignment, dates, adjusted=adjusted)
            self.assertEqual(model["schedule"][0]["duration_s"], 172800)
            a, b, c = study.cumulative_water(model)
            self.assertEqual(a, 0)
            self.assertAlmostEqual(b, expected)
            self.assertAlmostEqual(c, expected-30)
        with self.assertRaisesRegex(ValueError, "increase"):
            regions.workbook_schedule(rows, assignment, [*dates, dates[-1]], adjusted=False)

    def test_pressure_and_saturation_weights(self):
        zeros = dict.fromkeys(regions.COMP, 0.)
        cells = {i: dict(pressure=p, hc=h, pv=10, water=10-h, gas=0, inventory=zeros,
                         exported=zeros, out=zeros)
                 for i, p, h in [(2, 300, 1), (4, 340, 3), (5, 300, .01), (7, 360, 0), (9, 360, 0)]}
        self.assertAlmostEqual(regions.aggregate(cells, "F14")["pressure"], 330.)
        self.assertAlmostEqual(regions.aggregate(cells, "F14")["sw"], .8)
        self.assertAlmostEqual(regions.aggregate(cells, "Water")["pressure"], 340.)

    def test_calibration_isolates_later_reports_and_checks_clock(self):
        days = ["2012-12-30", "2012-12-31", "2013-01-01"]
        zero = dict.fromkeys(regions.COMP, 0.)
        group = dict(sw=.3, sg=0., inventory=zero, out=zero, exported=zero, pressure=300.)
        hist = [dict(date=d, cells={k: group for k in regions.GROUPS}) for d in days]
        field = [dict(date=d, pressure_bar=300.) for d in days]
        tank = dict(pressure_pa=337e5, pore_volume_m3=1., inventory_sm3=zero,
                    net_inflow_sm3=zero, sw=.3, sg=0.)
        tanks = [dict(tank, id=k) for k in regions.GROUPS]
        report = dict(states=[dict(time_s=t, tanks=tanks) for t in (0., 86400.)])
        model = dict(schedule=regions.schedule(hist))
        with patch.object(regions.rumbal, "run", return_value=report) as solve:
            result, scores, best = regions.calibrate(model, hist, field, "local")
        self.assertEqual(len(scores), 27)
        self.assertTrue(all(len(c.args[0]["schedule"]) == 1 for c in solve.call_args_list))
        self.assertEqual(len(result["schedule"]), 2)
        self.assertEqual(best["loss_bar"], 0.)
        report["states"][1]["time_s"] += 1
        with self.assertRaisesRegex(ValueError, "Misaligned"):
            regions.comparisons(report, hist[:2], field[:2])
        with self.assertRaisesRegex(ValueError, "increase"):
            regions.schedule([hist[0], hist[0]])

    @unittest.skipUnless(all(os.getenv(k) for k in ("VOLVE_PRT_ZIP", "VOLVE_XLSX", "RUMBAL_BIN")),
                         "Provide both pinned inputs and RUMBAL_BIN to replay all four cells")
    def test_pinned_replay(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            study.run(SimpleNamespace(output=out, archive=Path(os.environ["VOLVE_PRT_ZIP"]),
                                      xlsx=Path(os.environ["VOLVE_XLSX"]), binary=os.environ["RUMBAL_BIN"],
                                      download=False, grid_results=None))
            stats = read(out, "reservoir.json")
            self.assertEqual(len(table(out/"reference.csv")), 340*11)
            self.assertEqual(stats["printed_balance"]["water"]["signed_sm3"], 4539.)
            self.assertEqual(len(table(out/"completions.csv")), 2214)
            self.assertEqual(len(stats["candidates"]), 27)
            self.assertLess(stats["refinement"]["max_bar"], .559)
            for name, mae in (("matched", 13.996601), ("raw", 58.392539), ("adjusted", 17.156569)):
                case = stats["scenarios"][name]
                self.assertAlmostEqual(case["all"]["field"]["mae_bar"], mae, delta=1e-5)
                self.assertEqual(case["early"]["field"]["n"], 191)
                self.assertEqual(case["late"]["field"]["n"], 148)
                self.assertTrue(case["darcy"]["passed"])
                self.assertEqual(case["darcy"]["steps"], 339)
                self.assertEqual(len(table(out/name/"darcy-faces.csv")), 339*5)
                seq = table(out/name/"regions.csv")
                self.assertEqual(len(seq), 340*4)
                for row in seq[:4]:
                    for c in regions.COMP:
                        self.assertAlmostEqual(float(row[c]), float(row[c+"_reference"]), delta=1e-5)
                for i in range(0, len(seq), 4):
                    for c in regions.COMP:
                        self.assertAlmostEqual(fsum(float(r[c+"_export"]) for r in seq[i:i+4]),
                                               0., delta=1e-4)
            history = table(out/"field-history.csv")
            self.assertAlmostEqual(float(history[0]["matched"]), 329.61, delta=.005)
            last = history[-1]
            self.assertAlmostEqual(float(last["raw_net_water_in_sm3"]), 15011555.18, delta=.01)
            self.assertAlmostEqual(float(last["matched_net_water_in_sm3"]), 14400379., delta=.01)
            wells = read(out, "wells.json")
            self.assertEqual(wells["survey"]["n"], 800)
            self.assertAlmostEqual(wells["survey"]["mae_bar"], 12.472922, delta=1e-5)
            self.assertEqual([r["date"] for r in wells["failed"]], ["2008-06-04"]*2)
            self.assertNotIn("__PAYLOAD__", (out/"index.html").read_text(encoding="utf8"))
