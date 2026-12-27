"""Offline checks for matched-time visualizations."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from bench.volve import analysis


class VolveAnalysisTests(unittest.TestCase):
    def test_alignment_includes_eighteen_positive_endpoints_and_initialization(self):
        times = (1, 4, 7.5, 11, 21, 31, 41, 51, 57, 61, 71, 81, 91, 101, 111, 121, 125, 131)
        shared = [{"day": d} for d in (0, *times)]
        runs = dict(cpu=shared, metal=shared, parity=shared[1:])
        self.assertEqual(analysis.aligned_days(runs), [0, *times])
        runs["parity"].pop()
        with self.assertRaisesRegex(ValueError, "shared Flow"):
            analysis.aligned_days(runs)

    def test_only_paired_observations_and_duplicate_detection(self):
        with TemporaryDirectory() as tmp:
            base = Path(tmp)
            first = "day,field,n,i,j,k,max_abs,mae,bias,worst_signed,darcy,flow\n"
            values = "".join(f"1,{name},1,1,2,3,0.1,0.1,-0.1,-0.1,0.2,0.3\n"
                             for name in ("pressure", "sw", "sg", "so"))
            (base/"cells.csv").write_text(first+values)
            (base/"field.csv").write_text("day,vector,darcy,flow\n1,FPR,100,98\n2,FPR,90,89\n")
            (base/"effective-completions.csv").write_text(
                "day,well,i,j,k,status,delta_pressure_bara,delta_oil_sm3_day,"
                "delta_water_sm3_day,delta_gas_sm3_day\n"
                "1,ONE,1,2,3,both,1,-5,0,-25\n"
                "1,TWO,2,2,3,both,2,3,-1,30\n"
                "1,NO,3,2,3,flow_only,,,,\n")
            (base/"balance.csv").write_text("day,component,darcy_sm3,flow_sm3\n1,O,0,0\n")
            snapshot, = analysis.series(base)
            self.assertEqual(snapshot["field"]["FPR"], [100., 98.])
            self.assertEqual(snapshot["perf"]["oil_sm3_day"]["delta"], -5.)
            self.assertEqual(snapshot["perf"]["gas_sm3_day"]["well"], "TWO")
            self.assertEqual(snapshot["balance"], {"O": [0., 0.]})
            (base/"cells.csv").write_text(first + values*2)
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                analysis.series(base)

    def test_template_has_no_remote_dependency(self):
        text = Path(analysis.__file__).with_suffix(".html").read_text()
        self.assertIn('id="time"', text)
        self.assertIn('id="map"', text)
        self.assertIn("default-src 'none'", text)
        self.assertNotIn("https://", text)
        self.assertNotIn("fetch(", text)
