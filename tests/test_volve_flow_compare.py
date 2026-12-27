"""Small synthetic unformatted Eclipse fixtures for the Volve comparison."""
from argparse import Namespace
from importlib.util import find_spec
import json
from pathlib import Path
import struct
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree

from bench.volve import flow_compare as fc


def block(payload):
    n = struct.pack(">i", len(payload))
    return n + payload + n


def keyword(name, kind, data):
    code = {"INTE": "i", "DOUB": "d", "REAL": "f", "CHAR": "8s", "MESS": "b"}[kind]
    header = block(struct.pack(">8si4s", name.ljust(8).encode(), len(data), kind.encode()))
    # Split the payload over multiple records to exercise block handling.
    return header + b"".join(block(struct.pack(">"+code, v.ljust(8) if kind == "CHAR" else v)) for v in data)


def well_records():
    h = [0]*35
    h[2] = 1
    h[8:12] = [2, 1, 3, 3]
    h[16:18] = [2, 2]
    h[24], h[27] = 5, 2
    h[32], h[34] = 6, 35
    connection = [1, 1, 1, 3, 0, 1]
    return dict(INTEHEAD=h, ZWEL=["PROD", "", "INJ", ""],
                IWEL=[0, 0, 0, 0, 1, 0, 0, 0, 0, 2],
                ICON=connection+[0]*6+[1, 2, 1, 3, 0, -1]+connection,
                XCON=[17., 1., 51.]+[0.]*31+[197.]+[0.]*70+[0., -6.5, 0.]+[0.]*31+[205.])


def restart(day):
    data = keyword("SEQNUM", "INTE", [1]) + keyword("DOUBHEAD", "DOUB", [day])
    for k, arr in well_records().items():
        if k == "ZWEL":
            data += keyword(k, "CHAR", [x.ljust(8).encode() for x in arr])
        else:
            data += keyword(k, "DOUB" if k == "XCON" else "INTE", arr)
    for k, v in zip(fc.CELLS.values(), [201., .5, .25, 135.], strict=True):
        data += keyword(k, "REAL", [v]*3)
    return data + keyword("ENDSOL", "MESS", [])


class BinaryComparison(unittest.TestCase):
    def test_restart_prefix_ends_cleanly_during_live_run(self):
        with TemporaryDirectory() as folder:
            p = Path(folder)/"RUN.UNRST"
            p.write_bytes(restart(0.) + restart(1.1) + b"\0\0\0")
            complete = list(fc.restarts(p, 1.1))
            self.assertEqual([s["DOUBHEAD"][0] for s in complete], [0., 1.1])
            self.assertEqual(fc.completions(complete[1]), fc.completions(well_records()))
            with self.assertRaisesRegex(ValueError, "Truncated"):
                list(fc.restarts(p))
            p.write_bytes(restart(1.) + restart(.5))
            with self.assertRaisesRegex(ValueError, "Unordered"):
                list(fc.restarts(p))
            p.write_bytes(keyword("PRESSURE", "REAL", [1., 2.])[:-3])
            with self.assertRaisesRegex(ValueError, "Incomplete"):
                list(fc.arrays(p))

    def test_time_match_is_ambiguous_or_exact_at_stored_precision(self):
        t = struct.unpack(">f", struct.pack(">f", 1.1))[0]
        self.assertEqual(fc.at_time([t], 1.1), t)
        self.assertIsNone(fc.strict_match([t], 1.1))
        self.assertIsNone(fc.at_time([t], 1.1001))
        with self.assertRaisesRegex(ValueError, "Ambiguous"):
            fc.at_time([t, 1.1], 1.1)
        with self.assertRaisesRegex(ValueError, "Ambiguous"):
            fc.strict_match([1, 1.000000001], 1)

    def test_open_completion_offsets_padding_status_and_sign(self):
        producer, injector = fc.completions(well_records())
        self.assertEqual(producer, dict(well="PROD", ijk=[1, 1, 3], rates=[17., 1., 51.],
                                        pressure_bara=197.))
        self.assertEqual(injector["rates"], [0., -6.5, 0.])
        self.assertEqual(injector["pressure_bara"], 205.)
        model = [dict(injector, rates=[0., -7., 0.])]
        a, b = fc.paired_completions(12, model, [producer, injector], {"SHUT_PROD": True})
        self.assertEqual(a["delta_water_sm3_day"], -.5)
        self.assertEqual(b["status"], "flow_only")
        self.assertTrue(b["darcy_shut"])
        self.assertIsNone(b["delta_oil_sm3_day"])
        with self.assertRaisesRegex(ValueError, "Ambiguous completion"):
            fc.index_completions([injector, injector])

    def test_ledgers_use_first_valid_inventory_and_both_signs(self):
        initial = dict(FWIP=10., FWPT=1., FWIT=2.)
        later = dict(FWIP=13., FWPT=3., FWIT=7.)
        rows = list(fc.balances([(0, {}, {}), (1, initial, initial),
                                 (2, dict(later, FWIP=12.), later)]))
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[-1]["start_day"], 1)
        self.assertEqual(rows[-1]["darcy_sm3"], -1.)
        self.assertEqual(rows[-1]["flow_sm3"], 0.)
        self.assertAlmostEqual(rows[-1]["darcy_scaled"], -1./9.)

    def test_exchange_is_counted_once_and_missing_rates_stay_missing(self):
        def oil(k, rate):
            return dict(well="A", ijk=[1, 1, k], rates=[rate, 0., 0.], pressure_bara=225.)

        pairs = fc.paired_completions(4., [oil(1, 24.), oil(2, -20.)], [])
        row, _, _ = fc.exchange_rows(pairs)
        self.assertEqual(row["darcy_net"], 4.)
        self.assertEqual(row["darcy_exchange"], 20.)
        self.assertIsNone(row["flow_exchange"])
        self.assertIsNone(row["delta_exchange"])

    def test_efficiency_changes_after_close_and_leaves_pressure_alone(self):
        periods = fc.availability(b"WEFAC\n'A' 0.96 /\n/\nDATES\n1 'JAN' 2008 /\n/\n"
                                  b"WEFAC\n'A' 1.01 /\n/\nDATES\n2 'JAN' 2008 /\n/\nEND\n")
        rows = [dict(day=day, well="A", vector="WWIR", darcy=96., flow=100., delta=-4.)
                for day in (1., 1.5)]
        rows.append(dict(day=1., well="A", vector="WBHP", darcy=200., flow=201., delta=-1.))
        before, after, bhp = fc.apply_efficiency(rows, periods)
        self.assertEqual((before["delta"], after["delta"], bhp["delta"]), (0., -5., -1.))
        self.assertEqual(rows[0]["flow"], 100.)
        conn = dict(well="A", ijk=[1, 1, 3], rates=[0., -100., 0.], pressure_bara=200.)
        pairs = fc.paired_completions(.5, [dict(conn, rates=[0., -96., 0.])], [conn])
        adjusted, = fc.apply_efficiency(pairs, periods)
        self.assertEqual(adjusted["delta_water_sm3_day"], 0.)
        self.assertEqual(adjusted["flow_pressure_bara"], 200.)

    def test_summary_rejects_incompatible_units(self):
        with TemporaryDirectory() as folder:
            p = Path(folder)
            (p/"CASE.SMSPEC").write_bytes(keyword("KEYWORDS", "CHAR", [b"TIME", b"WBHP"])+
                                           keyword("WGNAMES", "CHAR", [b"", b"P"])+
                                           keyword("UNITS", "CHAR", [b"DAYS", b"PSIA"]))
            with self.assertRaisesRegex(ValueError, "PSIA"):
                fc.summary(p/"CASE")

    def test_continuation_preserves_ledger_and_rejects_overlap(self):
        with TemporaryDirectory() as folder:
            first = Path(folder)/"cpu.json"
            more = Path(folder)/"cpu-3.json"
            common = dict(active=3, initial=[1., 2., 3.], accepted=1, inventory_error=[0., 0., 0.])
            first.write_text(json.dumps(dict(**common, reports=[dict(TIME=1., FWIT=2.)])))
            more.write_text(json.dumps(dict(**common, reports=[dict(TIME=3., FWIT=5.)])))
            states = Path(folder)/"cpu-3-states"
            states.mkdir()
            (states/"day-3.csv").touch()
            combined, snapshots = fc.history_segments(first, [3])
            self.assertEqual(list(snapshots), [3.])
            self.assertEqual(combined["accepted"], 2)
            self.assertEqual([s["FWIT"] for s in combined["reports"]], [2., 5.])
            with self.assertRaisesRegex(ValueError, "Overlapping"):
                fc.history_segments(first, [3, 3])
            more.write_text(json.dumps(dict(**common, reports=[dict(TIME=2., FWIT=5.)])))
            with self.assertRaisesRegex(ValueError, "endpoint"):
                fc.history_segments(first, [3])


@unittest.skipUnless(find_spec("numpy"), "Install NumPy for array comparisons")
class GridComparison(unittest.TestCase):
    def test_connectivity_rejects_wraparound_and_omitted_active_k(self):
        grid = dict(ACTNUM=[1, 0, 0, 0, 1, 1], NNC1=[6], NNC2=[1])
        init = dict(TRANX=[0, 2, 0], TRANY=[0]*3, TRANZ=[1, 0, 0], TRANNNC=[3])
        ids, keys, v = fc.graph_edges(grid, init, (2, 1, 3))
        self.assertEqual(list(ids), [0, 4, 5])
        self.assertEqual(dict(zip(keys, v)), {4: 1., 4*6+5: 2., 5: 3.})
        with self.assertRaisesRegex(ValueError, "TRANZ endpoint"):
            fc.graph_edges(grid, dict(init, TRANZ=[0, 1, 0]), (2, 1, 3))
        with self.assertRaisesRegex(ValueError, "TRANX endpoint"):
            fc.graph_edges(dict(ACTNUM=[1]*6),
                           dict(TRANX=[0, 1, 0, 0, 0, 0], TRANY=[0]*6, TRANZ=[0]*6), (2, 1, 3))

    def test_synthetic_prefix_with_an_extra_darcy_and_a_missing_flow_step(self):
        with TemporaryDirectory() as folder:
            p = Path(folder)
            (p/"CASE.EGRID").write_bytes(keyword("ACTNUM", "INTE", [1, 0, 0, 0, 1, 1]))
            initial = dict(TRANX=[0, 2, 0], TRANY=[0]*3, TRANZ=[1, 0, 0], DEPTH=[20, 30, 30],
                           PORV=[10, 0, 0, 0, 10, 10])
            (p/"CASE.INIT").write_bytes(b"".join(keyword(n, "REAL", d) for n, d in initial.items()))
            (p/"CASE.UNRST").write_bytes(restart(0.)+restart(1.)+restart(2.)+b"\0")
            (p/"CASE.PRT").write_text("1 pinch-out connections generated\n")
            (p/"CASE.SMSPEC").write_bytes(keyword("KEYWORDS", "CHAR", [b"TIME", b"FPR"])+
                                           keyword("WGNAMES", "CHAR", [b"", b""])+
                                           keyword("UNITS", "CHAR", [b"DAYS", b"BARSA"]))
            (p/"CASE.UNSMRY").write_bytes(keyword("PARAMS", "REAL", [1., 201.])+
                                           keyword("PARAMS", "REAL", [2., 201.])+b"\0")
            (p/"summary.json").write_text('{"dims":[2,1,3]}')
            (p/"cells.csv").write_text("global,depth,edited_pv\n5,30,10\n0,20,10\n4,30,10\n")
            (p/"connections.csv").write_text("a,b,trans\n5,4,2\n0,4,1\n")
            (p/"columns.csv").write_text("i,j\n1,1\n2,1\n")
            (p/"day-2.csv").write_text("global,pressure,sw,sg,rs\n5,203,.5,.25,135\n"
                                        "0,201,.5,.25,135\n4,201,.5,.25,135\n")
            reports = [dict(TIME=.5), dict(TIME=2., FPR=203., completions=fc.completions(well_records()))]
            (p/"history.json").write_text(json.dumps(dict(reports=reports, metal_products=1)))
            args = Namespace(flow=p/"CASE", grid=p, history=p/"history.json", output=p/"out",
                             label="Fixture", days=None, snapshots=p, initial=None, cells=None)
            audit = fc.compare(args)
            self.assertEqual(json.loads((args.output/"grid.json").read_bytes()), audit["graph"])
            self.assertEqual(audit["unmatched_flow"], [1.])
            self.assertEqual(audit["unmatched_darcy"], [.5])
            self.assertEqual(audit["graph"]["bridges"]["n"], 1)
            self.assertEqual(audit["pinch_message"], [1])
            self.assertEqual(audit["backend"]["metal_products"], 1)
            self.assertEqual(audit["cells"]["pressure"]["worst_signed"], 2.)
            self.assertEqual(audit["cells"]["pressure"]["global_id"], 5)
            self.assertEqual(audit["connection_counts"]["both"], 2)
            self.assertEqual(audit["field"]["FPR"]["worst_signed"], 2.)
            self.assertEqual(len(fc.table(p/"out"/"coverage.csv")), 4)
            for filename in ["grid.svg", "comparison.svg"]:
                ElementTree.parse(p/"out"/filename)
            for mode in ["cpu", "metal"]:
                (p/(mode+".json")).write_text((p/"history.json").read_text())
                directory = p/(mode+"-states")
                directory.mkdir()
                pressure = "204" if mode == "metal" else "203"
                (directory/"day-2.csv").write_text((p/"day-2.csv").read_text().replace("203", pressure))
            peer = fc.parity(Namespace(flow=p/"CASE", grid=p, parity=p, output=p/"peer", days=None))
            self.assertEqual(peer["cells"]["pressure"]["worst_signed"], 1.)
            self.assertEqual(peer["cells"]["pressure"]["cpu"], 203.)
            self.assertEqual(peer["paired_cells"], 1)
            self.assertEqual(peer["flow_steps"], 2)
            (p/"day-2.csv").write_text((p/"day-2.csv").read_text().replace("5,203", "4,203"))
            with self.assertRaisesRegex(ValueError, "addresses differ"):
                fc.compare(args)
