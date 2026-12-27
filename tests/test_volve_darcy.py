"""Exercise the Darcy graph adapter with synthetic, independently solved inputs."""
from copy import deepcopy
import json
import os
from pathlib import Path
import tempfile
import unittest

from bench.volve import darcy


def triangular_case():
    m = json.loads((darcy.ROOT / "examples/connected_black_oil.json").read_text())
    del m["aquifers"]
    west, east = m["tanks"]
    west["initial"].update(pressure_pa=21e6, rs=85, sg=0)
    east["initial"].update(pressure_pa=20e6, rs=80, sg=0)
    water = deepcopy(east)
    water["id"] = "support"
    water["initial"].update(pressure_pa=18e6, rs=0, sw=1)
    m["tanks"].append(water)
    for tank in (west, east):
        m["connections"].append({"from": tank["id"], "to": "support",
                                 "transmissibility_m3": 1e-14})
    m["schedule"] = [
        dict(duration_s=86400, steps=2, controls=[
            dict(tank="west", withdrawal_sm3_s=dict(oil=1e-5, gas=8e-4, water=5e-6)),
            dict(tank="east", injection_sm3_s=dict(oil=0, gas=0, water=1.2e-5))]),
        dict(duration_s=172800, steps=1, controls=[])]
    return m


class DarcyReplay(unittest.TestCase):
    def test_field_units_and_signed_interval_amounts(self):
        data = darcy.deck(triangular_case()).splitlines()
        self.assertEqual([r for r in data if r.startswith("TSTEP")],
                         ["TSTEP 0.5 /", "TSTEP 0.5 /", "TSTEP 2.0 /"])
        records = [r.split()[2:] for r in data if r.startswith("-- VOLVE_NET ")]
        self.assertEqual(len(records), 3)
        oil, water, gas, _, inj, *_ = map(float, records[0])
        self.assertAlmostEqual(oil*darcy.STB, 0.432)
        self.assertAlmostEqual(water*darcy.STB, 0.216)
        self.assertAlmostEqual(gas*darcy.MSCF, 34.56)
        self.assertAlmostEqual(inj*darcy.STB, -0.5184)
        self.assertEqual([float(v) for v in records[2]], [0.]*9)
        self.assertEqual(len([r for r in data if r.startswith("-- VOLVE_FACE ")]), 3)

    def test_unsupported_physics_and_missing_steps_rejected(self):
        case = triangular_case()
        with self.assertRaisesRegex(ValueError, "Unmatched"):
            darcy.audit(case, dict(states=[]), "")
        case["tanks"][0]["depth_m"] += 1
        with self.assertRaisesRegex(ValueError, "equal depths"):
            darcy.deck(case)
        case = triangular_case()
        case["schedule"][0]["controls"][0]["producer"] = dict(control="bhp")
        with self.assertRaisesRegex(ValueError, "prescribed component"):
            darcy.deck(case)

    @unittest.skipUnless(os.getenv("RUMBAL_BIN"), "Requires RUMBAL_BIN and rustc")
    def test_independent_cpu_solution_and_corruption(self):
        import rumbal
        case = triangular_case()
        report = rumbal.run(case)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"Volve.DATA"
            path.write_text(darcy.deck(case))
            text = darcy.run(path)
        result, rows = darcy.audit(case, report, text)
        self.assertTrue(result["passed"], result)
        self.assertEqual(result["steps"], 3)
        self.assertEqual(len(rows["faces"]), 9)
        self.assertEqual(len(rows["cells"]), 12)
        self.assertGreater(rows["cells"][-1]["darcy_oil_sm3"], 0)
        self.assertLess(result["maxima"]["pressure_pa"], 0.1)
        with self.assertRaisesRegex(ValueError, "Unaligned"):
            darcy.audit(case, report, text.replace("STEP 1 0.5 ", "STEP 1 1.5 "))
        report["states"][1]["tanks"][0]["pressure_pa"] += 10
        report["states"][2]["connections"][1]["rate_sm3_s"]["oil"] += 1
        report["states"][3]["balance_error_sm3"]["oil"] = 50
        result, _ = darcy.audit(case, report, text)
        self.assertFalse(result["passed"])
        self.assertEqual(set(result["failures"]), {"pressure_pa", "relative_rate", "relative_balance"})
