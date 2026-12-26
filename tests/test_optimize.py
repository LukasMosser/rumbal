"""Independent enumeration through ordinary Production CLI calls."""
from copy import deepcopy
from itertools import product
import json
import math
from pathlib import Path
import unittest

import rumbal

EXAMPLE = Path(__file__).resolve().parents[1] / "examples/optimize.json"


class OptimizeTests(unittest.TestCase):
    def test_brute_force_from_accepted_cumulative_ledgers(self):
        study = json.loads(EXAMPLE.read_text())
        rumbal.validate(study)
        answer = rumbal.run(study)
        expected = []
        # Build each control sequence independently of the optimizer's combination order.
        for pressure, support in product([3e6, 5e6, 7e6], [False, True]):
            legal = True
            values = []
            for factor in [1.0, 1.3]:
                case = deepcopy(study["production"])
                case["kind"] = "production"
                case["wells"][0]["connection_m3"] *= factor
                for i in (0, 2):
                    case["schedule"][i]["separator_pressure_pa"] = pressure
                if support:
                    case["schedule"][1].update(shut_wells=["P1"], controls=[
                        dict(tank="T1", injection_sm3_s=dict(oil=0, water=0.0001, gas=0))
                    ])
                previous = previous_time = npv = 0.0
                for step in rumbal.run(case)["states"]:
                    exports = step["exported_sm3"]
                    injected = step["reservoir"]["injected_sm3"]
                    amount = (400 * exports["oil"] - 10 * exports["water"] + 0.1 * exports["gas"]
                              - 8 * injected["water"])
                    seconds = step["time_s"]
                    npv += (amount - previous) / math.exp(0.1 * seconds / 31557600)
                    previous = amount
                    feed = step["gathering"]["separator"]["feed_sm3_s"]
                    legal &= feed["oil"] + feed["water"] <= 0.00123
                    self.assertGreater(seconds, previous_time)
                    previous_time = seconds
                values.append(npv)
            mean = (3 * values[0] + values[1]) / 4
            candidate = answer["candidates"][len(expected)]
            self.assertAlmostEqual(candidate["expected_npv"], mean, delta=1e-6)
            self.assertAlmostEqual(candidate["worst_npv"], min(values), delta=1e-6)
            self.assertEqual(candidate["status"], "feasible" if legal else "infeasible")
            expected.append(mean if legal else -math.inf)
        self.assertEqual(answer["best_index"], expected.index(max(expected)))
        self.assertEqual(answer["outcome"], "optimal")
        self.assertEqual(rumbal.run(study), answer)
