"""Small edit and graph checks with an optional full Volve replay."""

import csv
from io import BytesIO
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from bench.volve import grid


class VolveGridTests(unittest.TestCase):
    def test_echo_edits_copy_overlaps_and_caps(self):
        # Two cells in I, one row, one layer. A copied field must survive
        # subsequent edits on the source. Repeated EQUALS edits overwrite.
        lines = BytesIO(b""" 0: -- ACTNUM
 1: ACTNUM
 1: 1 1 /
 1: PERMX
 1: 2 3 /
 0: COPY
 0: 'PERMX' 'PERMY' /
 0: /
 0: MULTIPLY
 0: 'PERMX' 10 1 2 1 1 1 1 /
 0: /
 0: MAXVALUE
 0: 'PERMX' 25 1 2 1 1 1 1 /
 0: /
 0: EQUALS
 0: 'MULTX' 0.2 1 1 1 1 1 1 / annotation
 0: -- 'MULTX' 0.1 2 2 1 1 1 1 /
 0: 'MULTX' 0.5 1 1 1 1 1 1 /
 0: /
 1: FLUXNUM
 1: 6 2 /
 0: MULTIREG
 0: PORV 0.91 6 F /
 0: /
 0: MULTIPLY
 0: PORV 2 1 2 1 1 1 1 /
 0: /
 0: PROPS
""")
        with patch.object(grid, "SIZE", 2):
            fields, shifts, faults, factors = grid._properties(lines)
        self.assertEqual(list(fields["PERMY"]), [2, 3])
        self.assertEqual(list(fields["PERMX"]), [20, 25])
        self.assertEqual(list(fields["PORV"]), [1.82, 2])
        self.assertEqual(faults, ["V0 1 1 1 1 1 1 X /"])
        self.assertEqual(factors, ["V0 0.5 /"])
        self.assertFalse(shifts)

    def test_corner_indices(self):
        self.assertEqual(grid._offset("1.5 1 0 1 0 1 63 1 0 1 0".split()), (0, 1.5))
        self.assertEqual(grid._offset("-3 0 1 0 1 1 63 0 1 0 1".split()), (217, -3))
        with self.assertRaises(ValueError):
            grid._offset("1.5 1 1 1 0 1 63 1 0 1 0".split())

    def test_pore_volume_before_minpv(self):
        with TemporaryDirectory() as tmp:
            src = Path(tmp)/"cells.csv"
            src.write_text("global,pv\n0,25\n1,53\n2,48\n")
            mask = grid._mask(src, [2., 0.91, 1.])
            self.assertEqual(list(mask[:3]), [1, 0, 0])

    def test_graph_checks_and_aggregation(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            src = out/"darcy-connections.csv"
            header = "a,b,axis,trans\n"
            src.write_text(header + "10800,1,0,3000\n0,10800,2,2500\n0,21600,2,2700\n")
            regions = {0: 1, 10800: 2, 1: 1, 21600: 2}
            active = {g: 1 for g in regions}
            self.assertEqual(grid._graph(out, active, regions), (3, 1))
            with (out/"region_pairs.csv").open() as stream:
                self.assertEqual(list(csv.DictReader(stream)), [
                    dict(fipnum_a="1", fipnum_b="2", links="3", trans_sum="7700.0")])
            for bad in ("0,1,0,nan", "0,1,0,0", "0,1,1,4", "0,1,0,2\n0,1,0,2"):
                src.write_text(header + bad + "\n")
                with self.assertRaises(ValueError):
                    grid._graph(out, active, regions)

    def test_balances_and_report_precision(self):
        pv = {k: 1. for k in range(1, 12)}
        expected = {0: 11., **pv}
        pair = [dict(i=1, j=1, k=1, depth_m=10.)]
        self.assertEqual(grid._verify(pv, expected, {0: 10.05}, pair)["completion_cells"], 1)
        with self.assertRaises(ValueError):
            grid._verify(pv, expected, {0: 10.051}, pair)
        with self.assertRaises(ValueError):
            grid._verify(pv, expected, {}, pair)
        with self.assertRaises(ValueError):
            grid._verify(pv, {**expected, 7: 2.}, {0: 10.}, pair)

    @unittest.skipUnless(all(os.getenv(k) for k in ("VOLVE_PRT_ZIP", "VOLVE_GRDECL", "DARCY_INIT")),
                         "Set VOLVE_PRT_ZIP, VOLVE_GRDECL and DARCY_INIT for local grid replay")
    def test_volve_static_grid(self):
        with TemporaryDirectory() as tmp:
            report = grid.build(Path(os.environ["VOLVE_PRT_ZIP"]), Path(os.environ["VOLVE_GRDECL"]),
                                Path(os.environ["DARCY_INIT"]), Path(tmp))
            self.assertEqual(report["active_cells"], 183545)
            self.assertEqual(report["columns"], 3455)
            self.assertEqual(report["minpv_removed_cells"], 19977)
            self.assertEqual(report["completion_cells"], 719)
            self.assertEqual(report["connections"], 508139)
            self.assertEqual(report["capped_tranz"], 71323)
            self.assertLessEqual(abs(report["field_error_rm3"]), 0.5)
            self.assertLessEqual(report["worst_region_error_rm3"], 0.5)
            self.assertLessEqual(report["max_completion_depth_error_m"], 0.05 + 1e-9)

    @unittest.skipUnless(os.getenv("VOLVE_FULLGRID"), "Set VOLVE_FULLGRID for the native NOGAP grid")
    def test_native_nogap_preserves_volumes_and_adds_seven_bridges(self):
        import json
        folder = Path(os.environ["VOLVE_FULLGRID"])
        report = json.loads((folder/"summary.json").read_text())
        self.assertTrue(report["native_pinch"])
        self.assertEqual(report["active_cells"], 183545)
        self.assertEqual(report["minpv_removed_cells"], 19977)
        self.assertLessEqual(abs(report["field_error_rm3"]), .5)
        self.assertEqual(report["connections"], 508146)
        self.assertEqual(report["darcy_grid_only"]["vertical_bridges"], 153)
        self.assertEqual(report["capped_tranz"], 0)
        with (folder/"darcy-connections.csv").open() as stream:
            direct = bridges = 0
            for row in csv.DictReader(stream):
                if int(row["axis"]) == 2:
                    if int(row["b"]) - int(row["a"]) == 10800:
                        direct += 1
                        self.assertLessEqual(float(row["trans"]), 2000.)
                    else:
                        bridges += 1
            self.assertEqual((direct, bridges), (167070, 153))
