"""Closed-form network tests, plus an opt-in check of the full static grid."""
from importlib.util import find_spec
import os
from pathlib import Path
import unittest

from bench.volve import upscale

HAS_SCIPY = find_spec("scipy") is not None and find_spec("numpy") is not None


class TankPartition(unittest.TestCase):
    def test_archived_contact_requires_both_directions(self):
        dates = [{"date": "2008-01-01"}, {"date": "2008-01-02"}]
        records = [b"  BALANCE  AT 0 DAYS", b"REPORT 0 1 JAN 2008",
                   b"  BALANCE  AT 1 DAYS", b"REPORT 1 2 JAN 2008",
                   b" : FIPNUM  REPORT REGION 8", b" :OUTFLOW TO REGION 9 : 1 : 4 : 12 :",
                   b" : FIPNUM  REPORT REGION 9", b" :OUTFLOW TO REGION 8 : -1 : -4 : -12 :"]
        row, = upscale.island_history(iter(records), dates)
        self.assertTrue(row["reverse_checked"])
        for end in [[], [b" :OUTFLOW TO REGION 8 : -1 : 4 : -12 :"], [records[-1]]*2]:
            with self.assertRaises(ValueError):
                upscale.island_history(iter(records[:-1]+end), dates)

    def test_metric_units_and_storage(self):
        # One m³/day at 1 cP across a 1 bar drop.
        self.assertAlmostEqual(upscale.METRIC_TO_SI * 1e5 / .001 * 86400, 1.)
        original = dict(id="Water", initial=dict(sw=1.), rock=dict(pore_volume_m3=50.))
        case = dict(tanks=[original], connections=[], schedule=[])
        split = upscale.split_storage(case, {"Water": .8})
        self.assertEqual(original["rock"]["pore_volume_m3"], 50.)
        a, b = split["tanks"]
        self.assertEqual([a["id"], b["id"]], ["Water", "isolated-Water"])
        self.assertEqual(a["rock"]["pore_volume_m3"], 40.)
        self.assertAlmostEqual(b["rock"]["pore_volume_m3"], 10.)
        with self.assertRaisesRegex(ValueError, "Invalid connected"):
            upscale.split_storage(case, {"Water": 1.1})

    def test_aggregation_preserves_hydrocarbon_weighting_and_export_sign(self):
        def tank(name, pv, p, sw, amount):
            return dict(id=name, pore_volume_m3=pv, pressure_pa=p*1e5, sw=sw, sg=0.,
                        net_inflow_sm3=dict(water=amount))
        p, cells = upscale.aggregate([tank("F12", 100., 300., .5, -20.),
                                      tank("Water", 100., 350., .9, 20.),
                                      tank("isolated-Water", 300., 337., 1., 0.)],
                                     {"F12": 337., "Water": 337.})
        self.assertAlmostEqual(cells["Water"]["pressure"], (350+3*337)/4)
        self.assertAlmostEqual(cells["Water"]["sw"], .975)
        self.assertAlmostEqual(p, (50*300+10*350)/60)
        self.assertEqual(cells["F12"]["export"], 20.)
        self.assertEqual(cells["Water"]["export"], -20.)

    def test_contact_removal_precedes_scaling(self):
        old = upscale.regions.connect(dict(tanks=[]), 2., 3., 4.)
        updated = [dict(e, transmissibility_m3=1.) for e in old["connections"]
                   if (e["from"], e["to"]) != ("F12", "Water")]
        cases = upscale.variants(old, updated, {})
        self.assertEqual(len(cases["previous"]["connections"]), 5)
        self.assertEqual([e["transmissibility_m3"] for e in cases["topology"]["connections"]],
                         [2., 3., 4., 4.])
        self.assertEqual(cases["conductance"]["connections"], updated)


@unittest.skipUnless(HAS_SCIPY, "Install NumPy and SciPy for the sparse graph tests")
class PairUpscaling(unittest.TestCase):
    def solve(self, pv, labels, active, edges):
        import numpy as np
        a, b, t = np.array(edges, dtype=float).T
        vol = np.asarray(pv, dtype=float)
        graph, _, _ = upscale.network(np.arange(len(pv)), vol, a, b, t)
        return upscale.pair_tests(graph, vol, np.asarray(labels),
                                  np.asarray(active, dtype=bool), 0, 1)

    def test_pv_distributed_source_resistance(self):
        # Total flow one. The three face fluxes are 1/4, 1 and 1/2.
        solved, = self.solve([1, 3, 2, 2], [0, 0, 1, 1], [1]*4,
                             [(0, 1, 4), (2, 1, 5), (2, 3, 8)])
        resistance = .25**2/4 + 1/5 + .5**2/8
        self.assertAlmostEqual(solved["effective_metric"], 1/resistance)
        self.assertAlmostEqual(solved["unit_flux"], 1.)
        self.assertLess(solved["total_abs_residual"], 1e-12)
        self.assertLess(solved["relative_power_error"], 1e-12)

    def test_island_and_external_bypass_are_excluded(self):
        # The interface in cells 0 and 1 belongs to an isolated island. The
        # path from 2 to 3 crosses group 2 and is sealed for the 0–1 test.
        kwargs = dict(pv=[1]*5, labels=[0, 1, 0, 1, 2], active=[0, 0, 1, 1, 1])
        edges = [(0, 1, 200.), (2, 4, 80.), (3, 4, 90.)]
        self.assertFalse(self.solve(**kwargs, edges=edges))
        tests = self.solve(**kwargs, edges=[*edges, (2, 3, 5.), (2, 3, 6.)])
        self.assertEqual(len(tests), 1)
        self.assertAlmostEqual(tests[0]["effective_metric"], 11.)

    def test_bad_graph(self):
        for edge in [(0, 1, 0.), (0, 0, 1.), (1, 2, 1.), (0, 1, float("nan"))]:
            with self.subTest(edge=edge), self.assertRaises(ValueError):
                self.solve([1]*2, [0, 1], [1]*2, [edge])

    @unittest.skipUnless(os.getenv("VOLVE_FULLGRID") and os.getenv("VOLVE_CONNECTED"),
                         "Set VOLVE_FULLGRID and VOLVE_CONNECTED to run the static Volve audit")
    def test_current_grid(self):
        model, info, columns = upscale.conductances(Path(os.environ["VOLVE_FULLGRID"]),
                                                   Path(os.environ["VOLVE_CONNECTED"]))
        self.assertEqual(len(model), 4)
        self.assertEqual(len(columns), 3455)
        self.assertEqual(info["completions"], 719)
        self.assertEqual(info["connected_cells"], 142937)
        self.assertAlmostEqual(info["connected_fraction"]["Water"], .7712017517854596)
        self.assertEqual(info["islands"][0]["cells"], 4100)
        self.assertEqual(info["islands"][0]["faces"], 26)
        self.assertEqual(info["pairs"][2]["effective_metric"], 0.)
        self.assertAlmostEqual(info["pairs"][0]["effective_metric"], 483.10181349, delta=1e-6)
