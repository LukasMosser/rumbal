"""Synthetic grid checks plus an optional replay against the local Volve report."""

from collections import Counter
from io import BytesIO
import os
from pathlib import Path
import unittest

from bench.volve import completions as grid


class CompletionTests(unittest.TestCase):
    def test_deck_index_and_projection(self):
        self.assertEqual(grid._index(1, 1, 1), 0)
        self.assertEqual(grid._index(2, 2, 2), 10800 + 108 + 1)
        self.assertEqual(grid._index(108, 100, 63), 680399)
        with self.assertRaises(ValueError):
            grid._index(109, 1, 1)
        # K planes, I running fastest. Zeros are excluded. Ties go to earliest K.
        self.assertEqual(grid._columns([1, 0, 3, 4, 2, 0, 2, 4, 2, 0, 0, 4], 2, 2),
                         [[2, 0], [3, 4]])

    def test_comments_recompletions_and_layer_range(self):
        heads, cells = grid._declarations(BytesIO(b""" 1: WELSPECS
 1: -- 'IGNORE' 'AREA' 1 2 1* 'OIL' /
 1: 'P' 'AREA' 9 8 1* 'OIL' /
 1: /
 1: COMPDAT
 1: --'P' 9 8 1 10 'OPEN' /
 1: 'P' 10 9 2 3 'OPEN' / corrected
 1: /
 1: COMPDAT
 1: 'P' 10 9 2 2 'SHUT' /
 1: /
"""))
        self.assertEqual(heads, {"P": (9, 8)})
        self.assertEqual(cells, {("P", 10, 9, 2), ("P", 10, 9, 3)})

    def test_distinct_open_cells_across_snapshots(self):
        a = dict(date="2008-01-01", i=1, j=2, k=1, status="OPEN", depth_m=2010., region=1)
        b = dict(a, i=2, k=9, region=2, depth_m=1990., status="SHUT")
        c = dict(b, i=3, k=6, region=3, depth_m=2020.)
        update = [dict(r, date="2009-01-01") for r in (a, b, c)]
        update[1]["status"] = "OPEN"
        s = grid._summarize([a, b, c] + update)
        self.assertEqual(s["regions"], [1, 2])
        self.assertEqual(s["open_count"], 2)
        self.assertEqual((s["k_min"], s["k_max"]), (1, 9))
        self.assertEqual((s["depth_min_m"], s["depth_max_m"]), (1990., 2010.))
        self.assertEqual(s["path"], [[1, 2], [2, 2], [3, 2]])
        self.assertEqual(s["open_ij"], [[1, 2], [2, 2]])
        self.assertIsNone(grid._summarize([c])["k_min"])

    @unittest.skipUnless(os.getenv("VOLVE_PRT_ZIP"), "Set VOLVE_PRT_ZIP to the Volve print archive")
    def test_original_report(self):
        data = grid.load(Path(os.environ["VOLVE_PRT_ZIP"]))
        rows, wells = data["connections"], data["wells"]
        self.assertEqual(len(rows), 2214)
        self.assertEqual(len({(r["well"], r["i"], r["j"], r["k"]) for r in rows}), 796)
        self.assertEqual(len({r["date"] for r in rows}), 13)
        self.assertEqual(len(data["barriers"]), 53)
        self.assertEqual(sum(bool(x) for row in data["map"] for x in row), 3455)
        self.assertEqual(data["map"][36][57], 1)
        self.assertEqual(data["map"][47][64], 2)
        self.assertEqual(wells["P-F-14"]["datum_m"], 2476.1)
        self.assertEqual(wells["P-F-14"]["depth_min_m"], 2813.3)
        self.assertEqual(wells["P-F-12"]["regions"], [1])
        self.assertEqual(wells["P-F-11B"]["regions"], [2, 4])
        self.assertEqual(wells["P-F-1C"]["regions"], [6])
        self.assertEqual(wells["P-F-15D"]["open_count"], 13)
        self.assertIsNone(wells["P-F-15C"]["workbook"])
        self.assertEqual(wells["I-F-5"]["workbook"], wells["P-F-5"]["workbook"])
        changes = Counter(r["date"] for r in rows if r["well"] == "P-F-12" and r["status"] == "OPEN")
        self.assertEqual(changes, {"2007-12-31": 26, "2010-09-24": 14,
                                   "2014-04-22": 14, "2014-11-28": 1})
