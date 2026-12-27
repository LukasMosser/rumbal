"""Public Volve study. All default tests are offline and use synthetic observations."""

import csv
from dataclasses import replace
from datetime import date
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from bench.volve import field, wells
from bench.volve.workbook import Row


DAY = date(2011, 1, 1)
SAMPLE = Row(DAY, "15/9-F-14", True, 20., 100., 25., 5000., None, 230., 80.)
STATES = [dict(date="2011-01-01", adjusted_bar=300.), dict(date="2011-01-02", adjusted_bar=298.)]


class VolveCases(unittest.TestCase):
    def test_flowing_and_calendar_clocks_are_distinct(self):
        wi = Row(DAY, "injector", False, 0., None, None, None, 81., None, None)
        rows = [SAMPLE, wi]
        daily = field.daily(rows, DAY, date(2011, 1, 3))
        self.assertEqual(daily[DAY], dict(oil=100., water=25., gas=5000., injection=81.))
        self.assertFalse(any(daily[date(2011, 1, 2)].values()))
        periods = field.period(1, **daily[DAY])
        self.assertAlmostEqual(periods["withdrawal_sm3_s"]["oil"]*86400, 100.)
        self.assertAlmostEqual(periods["injection_sm3_s"]["water"]*86400, 81.)
        samples, counts = wells.observations(rows, STATES)
        obs, = samples[SAMPLE.well]
        self.assertEqual(obs["liquid_sm3_day"], 150.)
        self.assertEqual(obs["water_cut"], .2)
        self.assertEqual(obs["tank_bar"], 299.)
        self.assertEqual(counts[wi.well]["injector"], 1)
        self.assertEqual(wells.screen(replace(SAMPLE, hours=25)), "included")
        self.assertEqual(wells.screen(replace(SAMPLE, dhp=0)), "no_downhole_pressure")
        self.assertEqual(wells.screen(replace(SAMPLE, hours=0)), "hours")
        with self.assertRaisesRegex(ValueError, "outside simulated dates"):
            field.daily(rows, DAY, DAY)

    def test_signed_water_credit_and_wefac_boundary(self):
        transfer = field.period(2, oil=20, water=-100, gas=1000, injection=10)
        self.assertEqual(transfer["withdrawal_sm3_s"]["water"], 0.)
        self.assertAlmostEqual(transfer["injection_sm3_s"]["water"]*172800, 110.)
        self.assertEqual(field.factor(date(2012, 2, 28)), .99)
        self.assertEqual(field.factor(date(2012, 2, 29)), .98)
        self.assertEqual(wells.screen(replace(SAMPLE, water=-1)), "incomplete_or_negative_volumes")

    def test_independent_ledger_detects_moved_and_reversed_transfer(self):
        zero = dict.fromkeys(field.COMPONENTS, 0.)
        initial = dict(time_s=0, inventory_sm3=field.INITIAL, produced_sm3=zero, injected_sm3=zero)
        end = dict(time_s=86400, inventory_sm3=dict(field.INITIAL, water=field.INITIAL["water"]+9.),
                   produced_sm3=zero, injected_sm3=dict(zero, water=9.))
        dates = [DAY, date(2011, 1, 2)]
        flow = [dict(zero, water=-9.)]
        self.assertEqual(field.check_balance([initial, end], dates, flow)["water"]["signed_sm3"], 0.)
        with self.assertRaisesRegex(ValueError, "Unaligned"):
            field.check_balance([initial, dict(end, time_s=0)], dates, flow)
        with self.assertRaisesRegex(ValueError, "Unreconciled water"):
            field.check_balance([initial, end], dates, [dict(zero, water=9.)])

    def test_nonnegative_slopes_and_holdout_isolation(self):
        self.assertEqual(wells.regression([0, 1, 2], [4, 3, 2]), (3., 0., 0.))
        self.assertEqual(wells.regression([1, 1, 1], [2, 4, 6]), (4., 0., 0.))
        self.assertEqual(wells.regression([0, 1, 0, 1], [1, 3, 5, 7], [0, 0, 1, 1]), (1., 2., 4.))
        data = [dict(holdout=(q == 4), tank_bar=300., observed_bar=280-10*q,
                     wellhead_bar=90., liquid_sm3_day=1000*q, water_cut=.2) for q in range(1, 5)]
        params = wells.fit(data)
        data[-1]["observed_bar"] = 100.
        self.assertEqual(params, wells.fit(data))
        self.assertEqual(wells.predict(data[-1], params)["drawdown_bar"], 240.)

    def test_signed_error_and_worst_location(self):
        values = [dict(date="a", well="A", p=1, ref=3), dict(date="b", well="B", p=2, ref=1)]
        s = field.errors(values, "p", "ref")
        self.assertEqual((s["bias_bar"], s["mae_bar"], s["worst_bar"]), (-.5, 1.5, -2))
        self.assertEqual((s["worst_date"], s["worst_well"]), ("a", "A"))

    @unittest.skipUnless(all(os.getenv(k) for k in ("VOLVE_PRT_ZIP", "VOLVE_XLSX", "RUMBAL_BIN")),
                         "Provide the pinned Volve archives and RUMBAL_BIN to replay the field")
    def test_replay_real_field_and_gauges(self):
        from bench.volve.__main__ import build
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            s = build(Path(os.environ["VOLVE_XLSX"]), Path(os.environ["VOLVE_PRT_ZIP"]),
                      out, os.environ["RUMBAL_BIN"])
            self.assertEqual(s["field"]["days"], 3197)
            self.assertAlmostEqual(s["field"]["daily_water_credit_sm3"], 532.17)
            for key, value in (("tank_bar", 55.238532), ("adjusted_bar", 14.642256),
                               ("matched_bar", 11.575961)):
                self.assertEqual(s["field"][key]["n"], 339)
                self.assertAlmostEqual(s["field"][key]["mae_bar"], value, delta=1e-5)
            failures = s["wells"]["failed_traverses"]
            self.assertEqual([(x["well"], x["date"]) for x in failures], [("15/9-F-12", "2008-06-04")])
            self.assertIn("subcritical", failures[0]["reason"])
            self.assertEqual(s["wells"]["traverses"]["solved"], 3372)
            for key, count, mae in (("tubing_bar", 2043, 13.203493), ("drawdown_bar", 2043, 20.185518),
                                    ("lift_bar", 800, 11.544544)):
                result = s["wells"]["holdout"][key]
                self.assertEqual(result["n"], count)
                self.assertAlmostEqual(result["mae_bar"], mae, delta=1e-5)
            with (out / "pressure.csv").open() as f:
                self.assertEqual(len(list(csv.DictReader(f))), 5544)
            model = json.loads((out / "tank-workbook.json").read_text())
            self.assertEqual(len(model["schedule"]), 3197)
            self.assertNotIn("__VOLVE_DATA__", (out / "index.html").read_text(encoding="utf-8"))
