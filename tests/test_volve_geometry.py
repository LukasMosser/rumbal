"""Gauge-to-wellhead geometry and the independent March 2009 rate steps."""

from pathlib import Path
import unittest

from bench.volve import geometry, wells


class VolveGeometry(unittest.TestCase):
    def test_interpolate_survey_and_subtract_port_once(self):
        for well, md, tvd in (("15/9-F-12", 2929., 2739.1 + 28.5 * 23.7 / 39.2),
                              ("15/9-F-14", 2547.5, 2533.9 + 2. * 36. / 40.5)):
            with self.subTest(well=well):
                shape = geometry.profile(well)
                self.assertAlmostEqual(shape["length_m"], md - 20.)
                self.assertAlmostEqual(shape["rise_m"], tvd - 20.)
                self.assertLess(shape["rise_m"], shape["length_m"])
                self.assertAlmostEqual(shape["diameter_m"], .1570736)
                surface = geometry.profile(well, wellhead_md_m=0.)
                self.assertAlmostEqual(surface["rise_m"], tvd)
                self.assertAlmostEqual(surface["length_m"], md)
                for (m, z), (n, y) in zip(shape["survey"], shape["survey"][1:]):
                    self.assertGreater(n, m)
                    self.assertGreater(y, z)
                    self.assertLessEqual(y-z, n-m+1e-9)
                with self.assertRaises(ValueError):
                    geometry.profile(well, wellhead_md_m=250.)

    def test_geometry_keeps_the_same_pressure_control_rates_and_fluid(self):
        row = dict(well="15/9-F-12", oil_sm3_day=864., gas_sm3_day=86400.,
                   water_sm3_day=432., wellhead_bar=50.)
        pvt = {"gas": {"points": [dict(pressure_pa=5_000_000., b=.02)]}}
        expected = wells.lift_case(row, pvt)
        expected["pipe"].update(length_m=2909., rise_m=geometry.profile(row["well"])["rise_m"],
                                diameter_m=geometry.TUBE_ID_M)
        case = geometry.lift_case(row, pvt)
        self.assertEqual(case, expected)
        self.assertEqual(case["outlet_pressure_pa"], 5_000_000.)
        self.assertEqual(case["rate_sm3_s"], dict(oil=.01, gas=1., water=.005))

    def test_low_and_high_rate_line_with_middle_rate_withheld(self):
        for well, pi, expected_error in (("15/9-F-12", 3000./13.6, -.3),
                                         ("15/9-F-14", 2650./15.5, 1.8113207547)):
            with self.subTest(well=well):
                test = geometry.rate_test(well)
                self.assertAlmostEqual(test["apparent_pi_sm3_day_bar"], pi)
                self.assertAlmostEqual(test["middle_error_bar"], expected_error)
                low, mid, high = test["points"]
                self.assertTrue(mid["holdout"])
                self.assertEqual(mid["rate_sm3_day"], 3000.)
                for point in (low, high):
                    self.assertFalse(point["holdout"])
                    self.assertAlmostEqual(point["predicted_bar"], point["pressure_bar"])

    def test_mismatched_report_is_rejected_before_parsing(self):
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            geometry.verify_drilling_reports(Path(__file__))
