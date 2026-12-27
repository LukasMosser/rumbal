"""Offline checks for the Volve simulation report and fluid table conversion."""

from io import BytesIO
import os
from pathlib import Path
import unittest

from bench.volve import reference


def report(number, days, stamp, pressure, outflow):
    lines = [b""] * 20
    lines[0] = f"  REPORT {number}   {stamp}   * RUN".encode()
    lines[5] = b": FIELD TOTALS :"
    lines[6] = f": PAV = {pressure} BARSA :".encode()
    lines[13] = b":CURRENTLY IN PLACE : 21967455. 21967455.: 81270001. : 0. 3036404371. 3036404371.:"
    lines[15] = b":OUTFLOW THROUGH WELLS :" + outflow
    return f"  BALANCE  AT {days}.00 DAYS\n".encode() + b"\n".join(lines) + b"\n"


class VolveReference(unittest.TestCase):
    def test_first_region_si_units_and_domain_extensions(self):
        data = BytesIO(b""" 1: PVTW
 1: -- comment
 1: 220 1.02 3E-5 0.4 1E-4 / -- first region
 1: 221 1.04 4E-5 0.5 1E-4 /
 1: PVTO
 1: 25 50 1.2 2
 1:    650 1.1 3 /
 1: 120 250 1.5 1
 1:     800 1.4 2 /
 1: /
 1: 30 50 1.3 4 /
 1: PVDG
 1: 50 0.02 0.01
 1: 350 0.004 0.03 /
 1: 50 0.04 0.02
""")
        pvt = reference._pvt(data)
        water = pvt["water"]
        self.assertEqual(water["reference_pressure_pa"], 22e6)
        self.assertEqual(water["viscosity_pa_s"], 0.0004)
        self.assertAlmostEqual(water["compressibility_pa_inv"], 3e-10, places=18)
        self.assertAlmostEqual(water["viscosibility_pa_inv"], 1e-9, places=18)
        low, first, last, high = pvt["oil"]["branches"]
        self.assertEqual((low["rs"], first["rs"], last["rs"], high["rs"]), (0, 25, 120, 238.75))
        self.assertEqual(first["points"][1], dict(pressure_pa=65e6, b=1.1, viscosity_pa_s=0.003))
        self.assertEqual(low["points"][0]["pressure_pa"], 1e5)
        self.assertEqual(high["points"][0]["pressure_pa"], 50e6)
        self.assertAlmostEqual(high["points"][0]["b"], 1.875)
        self.assertAlmostEqual(high["points"][0]["viscosity_pa_s"], 0.001 * 2**(-1.25))
        gas = pvt["gas"]["points"]
        self.assertEqual(len(gas), 3)
        self.assertEqual(gas[-1]["pressure_pa"], 50e6)
        self.assertAlmostEqual(gas[-1]["b"], 0.0028)
        self.assertEqual(gas[-1]["viscosity_pa_s"], gas[-2]["viscosity_pa_s"])

    def test_field_totals_july_spelling_and_signed_water(self):
        initial = report(0, 0, "31 DEC 2007", 329.61, b" 0.: 0.: 0.:")
        july = report(1, 183, "1 JLY 2008", 301.23, b" 321.: -123.: 42000.:")
        rows = reference._history(BytesIO(initial + b" : PAV = 99 BARSA:\n" + july))
        self.assertEqual(rows[1], dict(date="2008-07-01", pressure_bar=301.23,
                                       oil=321, water=-123, gas=42000))
        with self.assertRaisesRegex(ValueError, "initial FIELD TOTALS"):
            reference._history(BytesIO(initial.replace(b"81270001", b"81270002")))
        with self.assertRaisesRegex(ValueError, "sequence or date"):
            reference._history(BytesIO(initial + july.replace(b"183.00", b"184.00")))

    @unittest.skipUnless(os.getenv("VOLVE_PRT_ZIP"), "Set VOLVE_PRT_ZIP to the pinned simulation ZIP")
    def test_original_simulation(self):
        pvt, rows = reference.load(Path(os.environ["VOLVE_PRT_ZIP"]))
        self.assertEqual(len(rows), 340)
        self.assertEqual(min(rows, key=lambda r: r["pressure_bar"])["date"], "2008-10-07")
        self.assertEqual(rows[-1], dict(date="2016-10-01", pressure_bar=341.68,
                                        oil=9980819, water=-14400379, gas=1443979050))
        self.assertEqual([len(branch["points"]) for branch in pvt["oil"]["branches"][1:-1]],
                         [14, 13, 12, 11, 10, 9])
        self.assertEqual(pvt["oil"]["branches"][-2]["points"][0]["b"], 1.51746)
        self.assertEqual(pvt["gas"]["points"][-2]["b"], 0.003929)
        self.assertAlmostEqual(pvt["water"]["compressibility_pa_inv"], 3.1289e-10, places=18)
