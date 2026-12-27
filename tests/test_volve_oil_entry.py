"""Pure Python checks of the Volve replay and the oil-bearing limit."""
import unittest

from bench.volve import matched_deck, oil_entry as study, oil_front


class OilEntryTests(unittest.TestCase):
    def test_two_cell_gravity_limit_and_component_ratio(self):
        gravity = -10 * 9.80665e-5 / 2
        dp = gravity * (714 + (714 + 681) / 2)
        donors = [(dp, gravity, 714, 12, 128.8)]
        dry = oil_front.balance(donors, (0, 0), 10, lambda rs: (681, 230))
        self.assertEqual(dry[:4], (0, 0, 1, None))
        oil, gas, sw, rs, _, _ = oil_front.balance(donors, (0, 0), 10, lambda x: (714, 230))
        self.assertAlmostEqual(oil, 10 * 12 * abs(gravity) * (714 - 681) / 2)
        self.assertAlmostEqual(gas, 128.8 * oil)
        self.assertAlmostEqual(230 * (1 - sw), oil)
        self.assertAlmostEqual(rs, 128.8)
        second = oil_front.balance([(1, 0, 700, 1, 100)], (oil, gas), 2, lambda x: (714, 230))
        self.assertAlmostEqual(second[3], (gas + 200) / (oil + 2))

    def test_coverage_and_offline_report(self):
        rows = study.read(study.ARCHIVE / "steps.csv")
        self.assertEqual(len(rows), 300)
        html = study.render(rows)
        self.assertEqual(html.count("<option"), 20)
        self.assertIn("data:image/svg+xml;base64,", html)
        self.assertNotIn("__SERIES__", html)
        for case, location, peak in (("base", "53/28/38", 0.261912), ("retry", "52/28/43", 0.095241)):
            sample = max((r for r in rows if r["case"] == case and r["comparison"] == "parity"),
                         key=lambda r: float(r["sw_max_abs"]))
            self.assertEqual(float(sample["day"]), 57)
            self.assertEqual(sample["sw_ijk"], location)
            self.assertAlmostEqual(float(sample["sw_max_abs"]), peak, places=6)
        for change in ({"pairs": "201"}, {"sw_max_abs": "nan"}, {"day": "4"},
                       {"sw_ijk": "0/1/1"}, {"flow_O": ""}):
            with self.assertRaises(ValueError):
                study.validate([dict(rows[0], **change), *rows[1:]])
        with self.assertRaisesRegex(ValueError, "Missing"):
            study.validate(rows[:-1])

    def test_local_inventory_and_exported_residual(self):
        rows = study.read(study.ARCHIVE / "closure.csv")
        self.assertEqual(len(rows), 30)
        for row in rows:
            self.assertLess(abs(float(row["oil_error"])), 1e-10)
            self.assertLess(abs(float(row["gas_error"])), 1e-7)
        cell, = [r for r in rows if r["solver"] == "Flow" and float(r["day"]) == 41
                 and float(r["drop_shift_bar"]) == 0]
        self.assertEqual([cell[k] for k in "ijk"], ["59", "27", "43"])
        self.assertAlmostEqual(float(cell["sw"]), 0.989543782, places=8)
        self.assertAlmostEqual(float(cell["exported_sw"]), 0.999210358, places=8)
        self.assertLess(float(cell["exported_oil_residual"]), -float(cell["pressure_round_oil_sm3"]))

    def test_refuse_another_input_deck(self):
        with self.assertRaisesRegex(ValueError, "339-interval"):
            matched_deck.truncate(b"RUNSPEC\nSCHEDULE\nEND\n")
