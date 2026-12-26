"""Darcy replay, multiwell allocation and the pressure/transfer contract."""
import json
import os
from pathlib import Path
import unittest
from unittest.mock import patch

from rumbal import production as p


CASES = Path(__file__).resolve().parents[1] / "bench/production/cases"
HEADER = ("day,FOPR,FGPR,FWPR,FGIR,FWIR,FPR,FOPT,FGPT,FGIT,FWPT,FWIT,WBHP_P1,"
          "BPR_1,BWSAT_1,BGSAT_1,BRS_1,BOSAT_1,BRV_1")
ROW = "1,100,20,50,0,0,2025,100,20,0,50,0,2000,2025,.3,.1,.11,.6,.001"
STATS = dict(active_cells=1, accepted_steps=1, report_steps=1, rejected_steps=0,
             max_cnv=5e-12, max_balance=3e-12, inventory_error=[0, 1e-12, -1e-12])
BHP = {"P1": 2000 * p.PSI_PA}


def inputs(name="shared_manifold"):
    return json.loads((CASES / f"{name}.json").read_text()), CASES / f"{name}.DATA.in"


def read(**changes):
    fields = dict(zip(HEADER.split(","), ROW.split(","), strict=True))
    fields.update(changes)
    return p._read(HEADER + "\n" + ",".join(fields.values()), json.dumps(STATS),
                   [], ["T1"], BHP, p.DAY_S, None)


class ContractTests(unittest.TestCase):
    def test_explicit_completions(self):
        model, path = inputs()
        wells = {w["id"]: w for w in model["wells"]}
        template = path.read_text()
        self.assertEqual(p._template(template, model["reservoir"], wells), template)
        for invalid in (
            template.replace("P2 3 1 1 1 OPEN", "P2 1 1 1 1 OPEN"),
            template.replace("0.48 0.5", "0.49 0.5"),
            template.replace("5000 OIL", "5050 OIL"),
            template.replace("P2", "P3"),
            template.replace("FIELD\nOIL", "METRIC\nOIL"),
            template.replace("COMPDAT", "WPIMULT P1 2 /\n/\nCOMPDAT"),
            template + "TSTEP 1 /",
            template.rstrip()[:-1],
        ):
            with self.subTest(tail=invalid[-180:]), self.assertRaises(ValueError):
                p._template(invalid, model["reservoir"], wells)

    @patch.object(p, "validate")
    def test_no_silent_control_changes(self, _validate):
        for key in ("controls", "shut_wells", "min_bhp_pa"):
            model, path = inputs()
            if key == "min_bhp_pa":
                model["wells"][0][key] = 12e6
            else:
                model["schedule"][0][key] = ["P1"]
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "Darcy bridge"):
                p.solve(model, path)

    def test_field_conversions_and_interval(self):
        row, first = read()
        b = first["tanks"][0]
        self.assertAlmostEqual(b["pressure_pa"], 2025 * 6894.757293168, places=5)
        self.assertAlmostEqual(b["rs"], 0.11 * 28.316846592 / 0.158987294928)
        self.assertAlmostEqual(b["rv"], 0.001 * 0.158987294928 / 28.316846592, places=14)
        self.assertAlmostEqual(first["production_sm3_s"]["gas"], 20 * 28.316846592 / 86400)
        self.assertEqual(first["inventory_error"]["gas"], -1e-12)
        stats = json.dumps(dict(STATS, accepted_steps=2, report_steps=2))
        second = ROW.replace("1,", "1.5,", 1).replace("2025,100,20,0,50", "2025,150,30,0,75")
        reports = "\n".join((HEADER, ROW, second))
        args = stats, [row], ["T1"], BHP, 43200, first
        _, last = p._read(reports, *args)
        self.assertEqual(last["time_s"], 129600)
        self.assertAlmostEqual(last["produced_sm3"]["oil"], 150 * 0.158987294928)
        with self.assertRaisesRegex(ValueError, "prefix"):
            p._read(reports.replace("2025", "2026", 1), *args)

    def test_reject_hidden_steps_and_bad_reports(self):
        for change in (dict(accepted_steps=2), dict(rejected_steps=1), dict(report_steps=2),
                       dict(max_cnv=1e-6), dict(active_cells=2), dict(inventory_error=[0, 0, 1e-4])):
            with self.subTest(change=change), self.assertRaises(ValueError):
                p._read(HEADER + "\n" + ROW, json.dumps(dict(STATS, **change)),
                        [], ["T1"], BHP, p.DAY_S, None)
        for key, value in (("day", "2"), ("FWIT", "1"), ("FGPT", "21"), ("FWPR", "25"),
                           ("FOPT", "98"), ("BOSAT_1", ".59"), ("WBHP_P1", "2100"),
                           ("BPR_1", "NaN"), ("BRV_1", "-1"), ("BRS_1", "inf")):
            with self.subTest(key=key), self.assertRaises(ValueError):
                read(**{key: value})

    @patch.object(p, "run")
    def test_well_allocation_and_separator_checks(self, run):
        _, state = read()
        q = state["production_sm3_s"]
        fluid = dict(min_pressure_pa=1e6, max_pressure_pa=3e7)
        with self.assertRaisesRegex(ValueError, "fluid pressure interval"):
            p._allocation(state, {"P1": {}}, dict(fluid, max_pressure_pa=1e7), {}, None)
        p._allocation(state, {"P1": {}}, fluid, {}, None)
        self.assertEqual(state["rates_sm3_s"], {"P1": q})
        run.assert_not_called()

        wells = {k: dict(tank=k, connection_m3=1e-13) for k in ("T1", "T2")}
        state["bhp_pa"] = dict(T1=1.2e7, T2=1.1e7)
        state["tanks"].append(dict(state["tanks"][0], id="T2"))
        rates = {k: {c: v / 2 for c, v in q.items()} for k in wells}
        run.return_value = dict(rates_sm3_s=rates)
        p._allocation(state, wells, fluid, {}, None)
        self.assertEqual(run.call_args.args[0]["completions"][1]["bhp_pa"], 1.1e7)
        self.assertTrue(all(e == 0 for e in state["allocation_error_sm3_s"].values()))
        ports = {f"{c}_sm3_s": {k: q[k] if c == k else 0 for k in q} for c in q}
        state["gathering"] = dict(separator=dict(ports, feed_sm3_s=q))
        p._exports(state, None)
        self.assertAlmostEqual(state["transfer_error_sm3"]["water"], 0)
        ports["water_sm3_s"]["gas"] = 0.1
        with self.assertRaisesRegex(ValueError, "separator gas"):
            p._exports(state, None)
        ports["water_sm3_s"]["gas"] = 0
        with self.assertRaisesRegex(ValueError, "cumulative production"):
            p._exports(state, state)
        rates["T1"]["oil"] *= 0.5
        with self.assertRaisesRegex(ValueError, "oil well allocation"):
            p._allocation(state, wells, fluid, {}, None)

    def test_full_pressure_interference(self):
        # A zero first pivot and nonzero off-diagonals require a coupled solve.
        def evaluate(bhp):
            x, y = bhp["P1"] - 12e6, bhp["P2"] - 9e6
            return dict(bhp_pa=bhp, pressure_residual_pa={"P1": 2 * y, "P2": 3 * x + y})

        result = p._couple(evaluate, {"P1": 10e6, "P2": 10e6}, 1e6, 30e6)
        self.assertEqual(result["bhp_pa"], {"P1": 12e6, "P2": 9e6})
        self.assertEqual(result["newton_iterations"], 1)
        self.assertEqual(result["trials"], 4)
        with self.assertRaisesRegex(ValueError, "singular"):
            p._couple(lambda _: dict(pressure_residual_pa={"P1": 2}), {"P1": 3e6}, 1e6, 5e6)

    def test_nonlinear_backtracking_and_unattainable_root(self):
        # A full first Newton update overshoots the root at 4 MPa.
        def evaluate(bhp):
            x = bhp["P1"] / 1e6
            return dict(bhp_pa=bhp, pressure_residual_pa={"P1": (x * x - 16) * 1e6})

        result = p._couple(evaluate, {"P1": 1e6}, 1e6, 10e6)
        self.assertGreater(result["trials"], 1 + 2 * result["newton_iterations"])
        self.assertAlmostEqual(result["bhp_pa"]["P1"], 4e6, delta=p.TOL_PA)
        with self.assertRaisesRegex(ValueError, "stalled"):
            p._couple(evaluate, {"P1": 1e6}, 1e6, 3e6)


@unittest.skipUnless(os.environ.get("DARCY_BIN") and os.environ.get("RUMBAL_BIN"),
                     "set DARCY_BIN and RUMBAL_BIN for live Darcy production coupling")
class DarcyProductionTests(unittest.TestCase):
    def test_manifold_pressure_feedback_and_history(self):
        model, path = inputs()
        low, high = model["schedule"][:2]
        model["schedule"] = [dict(low, duration_s=86400, steps=1)]
        prefix, = p.solve(model, path)["states"]
        model["schedule"].append(dict(high, duration_s=43200, steps=1))
        first, second = p.solve(model, path)["states"]
        self.assertEqual(first, prefix)
        self.assertEqual(second["time_s"], 129600)
        for well in ("P1", "P2"):
            self.assertGreater(second["bhp_pa"][well], first["bhp_pa"][well])
            self.assertLess(second["rates_sm3_s"][well]["oil"], first["rates_sm3_s"][well]["oil"])
        for state in (first, second):
            self.assertGreater(state["trials"], 1)
            self.assertLessEqual(max(map(abs, state["pressure_residual_pa"].values())), p.TOL_PA)
            for c in p.UNITS:
                self.assertAlmostEqual(state["exported_sm3"][c], state["produced_sm3"][c],
                                       delta=2e-7 * state["produced_sm3"][c])

    def test_closed_well_static_limit(self):
        model, path = inputs("closed")
        for state in p.solve(model, path)["states"]:
            self.assertEqual(state["produced_sm3"], dict.fromkeys(p.UNITS, 0))
            self.assertGreater(state["bhp_pa"]["P1"], state["tanks"][0]["pressure_pa"])


if __name__ == "__main__":
    unittest.main()
