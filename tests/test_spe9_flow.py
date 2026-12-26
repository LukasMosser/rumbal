"""SPE9 restart, connection and substep checks without external solver output."""
import math
from pathlib import Path
import unittest
from unittest.mock import patch

from bench.spe9 import flow


class FlowReaderTests(unittest.TestCase):
    def test_replay_matches_recorded_precision_and_includes_internal_steps(self):
        h = [1]*35

        def record(index, day):
            cells = dict.fromkeys(("PRESSURE", "SWAT", "SGAS", "RS"), (1.,)*9000)
            return dict(SEQNUM=(index,), DOUBHEAD=(day,), INTEHEAD=h,
                        XWEL=(1.,), XCON=(1.,), **cells)

        initial = record(0, 0.)
        final = record(1, 10.)
        replay = [initial, record(1, 1.), record(2, 10.)]
        replay[-1]["PRESSURE"] = (1. + 1e-9,)*9000

        def records(path):
            return iter(replay if path.parent == Path("replay") else [initial, final])

        with patch.object(flow, "_records", records), patch.object(flow, "_summary", return_value=[1., 10.]):
            results = flow.check_restarts("baseline", "replay")
            self.assertEqual(results["values"]["PRESSURE"], 18000)
            self.assertGreater(results["max_abs"]["PRESSURE"], 0.)
            replay[-1]["XCON"] = (1. + 1e-9,)
            with self.assertRaisesRegex(ValueError, "XCON"):
                flow.check_restarts("baseline", "replay")
            replay[-1]["XCON"] = (1.,)
            replay[-1]["SWAT"] = (1. + 1e-6,)*9000
            with self.assertRaisesRegex(ValueError, "SWAT"):
                flow.check_restarts("baseline", "replay")
            replay.pop(1)
            with self.assertRaisesRegex(ValueError, "clock"):
                flow.check_restarts("baseline", "replay")

    def test_adaptive_summary_keeps_intermediate_solutions_and_checks_clocks(self):
        keys = [("TIME", "", 0, "DAYS")]
        keys.extend((k, "", 0, "") for k in sorted(flow._FIELD))
        keys.extend((k, well, 0, "") for well in flow._CELLS for k in sorted(flow._WELL))
        spec = list(zip(("KEYWORDS", "WGNAMES", "NUMS", "UNITS"), zip(*keys)))
        baseline = [1, 4, *range(10, 901, 10)]
        replay = baseline.copy()

        def arrays(path):
            if path.suffix == ".SMSPEC":
                yield from spec
                return
            altered = path.parent == Path("replay")
            for day in replay if altered else baseline:
                if day == 1 or day % 10 == 0:
                    yield "SEQHDR", (0,)
                # The discrepancy appears only at the intermediate day four.
                values = [float(day)] + [0.] * (len(keys) - 1)
                if altered and day == 4:
                    values[keys.index(("WBHP", "INJE1", 0, ""))] = 3.
                yield "PARAMS", values

        with patch.object(flow, "_arrays", arrays):
            self.assertEqual(flow.check_summary("baseline", "replay")["WBHP"], 3.)
            replay.remove(4)
            with self.assertRaisesRegex(ValueError, "clocks"):
                flow.check_summary("baseline", "replay")
            replay.insert(1, 1)
            with self.assertRaisesRegex(ValueError, "non-increasing"):
                flow.check_summary("baseline", "replay")

    def test_connection_direction_and_one_based_grid_identity(self):
        h = [0] * 35
        h[16], h[17], h[24], h[26], h[27], h[32], h[34] = 26, 5, 5, 25, 1, 6, 35
        r = dict(ZWEL=list(flow._CELLS), IWEL=[0]*130, XWEL=[0.]*650,
                 ICON=[0]*780, XCON=[0.]*4550)
        for i, name in enumerate(r["ZWEL"]):
            blocks = flow._CELLS[name]
            r["IWEL"][i*5+4] = len(blocks)
            r["XWEL"][i*25+6] = 4000.
            for j, g in enumerate(blocks):
                n = i*5 + j
                layer, rem = divmod(g-1, 600)
                y, x = divmod(rem, 24)
                r["ICON"][6*n:6*n+6] = [j+1, x+1, y+1, layer+1, 0, 1]
                r["XCON"][35*n+34] = 4050.
        first = 25*5
        r["XCON"][first*35+1] = -13.
        r["XCON"][(first+1)*35+1] = 3.
        r["XWEL"][25*25+1] = -10.
        r["XWEL"][25*25+23] = 27.
        iw = flow._wells(r, h)["INJE1"]
        self.assertEqual(iw["rate"], [0., 10., 0.])
        self.assertEqual(iw["cumulative"], [0., 27., 0.])
        self.assertEqual([c["block"] for c in iw["completions"]], [6600, 7200, 7800, 8400, 9000])
        self.assertEqual([c["rate"][1] for c in iw["completions"]], [13., -3., 0., 0., 0.])
        self.assertEqual(iw["completions"][0]["head"], 50.)
        r["ICON"][6*first+3] += 1
        with self.assertRaisesRegex(ValueError, "geometry"):
            flow._wells(r, h)

    def test_initial_solution_and_inventory_are_required_and_raw(self):
        h = [0]*35
        h[2] = 2
        h[8:12] = [24, 25, 15, 9000]
        r = dict(SEQNUM=(0,), DOUBHEAD=(0.,), INTEHEAD=h,
                 PRESSURE=(3600.,)*9000, SWAT=(0.3,)*9000, SGAS=(-1e-7,)*9000,
                 RS=(1.39,)*9000, FIPOIL=(1.,)*9000, FIPWAT=(2.,)*9000, FIPGAS=(3.,)*9000)
        initial = flow._step(r, 0, 0., 0.)
        self.assertEqual(initial["inventory"], [9000., 18000., 27000.])
        self.assertEqual(initial["blocks"][-1], (9000, 3600., 0.3, -1e-7, 1.39, 0.))
        self.assertEqual(initial["wells"], {})
        with self.assertRaisesRegex(ValueError, "clocks"):
            flow._step(r, 0, 1., 1.)
        for bad in ((), (math.nan,)*9000):
            with self.assertRaisesRegex(ValueError, "FIPGAS"):
                flow._step({**r, "FIPGAS": bad}, 0, 0., 0.)

    def test_crosscheck_allows_summary_rounding_but_detects_wrong_rate(self):
        col = ("FWIR", "", 0, "STB/DAY")
        step = {"injection": [0., 620.9797035751542, 0.], "day": 10.}
        flow._crosscheck(step, {col: 620.9796752929688})
        with self.assertRaisesRegex(ValueError, "FWIR"):
            flow._crosscheck(step, {col: 650.})
