"""Replay the archived SPE9 audit without Darcy, Flow or a network connection."""
import csv
from collections import defaultdict
import itertools
import json
import math
from pathlib import Path
import tempfile
import unittest

from bench.spe9 import compare, flow, report

CASE = Path(__file__).resolve().parents[1] / "bench/spe9"
RESULTS = CASE / "results"
DURATIONS = [1, 3, 6] + [10]*36 + [5, 5] + [10]*52
DAYS = list(itertools.accumulate(DURATIONS))


def rows(name):
    with (RESULTS / (name+".csv")).open(newline="") as f:
        yield from csv.DictReader(f)


def data(name):
    return json.loads((RESULTS / (name+".json")).read_text())


class SPE9(unittest.TestCase):
    def test_clocks_inputs_and_replay(self):
        hardware = data("hardware")
        self.assertIn("H100", hardware["gpu"])
        self.assertEqual(set(hardware["outputs"]), {"cpu", "cuda"})
        self.assertEqual(compare.digest(CASE/"dt.txt"), hardware["inputs"]["dt.txt"])
        self.assertEqual(list(map(float, (CASE/"dt.txt").read_text().split())), DURATIONS)
        for label in ("baseline", "matched", "closed"):
            meta = data("flow-"+label)
            self.assertEqual(meta["exit"], 0)
            for name, digest in meta["inputs"].items():
                self.assertEqual(digest, hardware["inputs"][name])
        summary = data("summary")
        self.assertTrue(summary["passed"])
        self.assertEqual(summary["grid_states"], 94*9000)
        self.assertEqual(summary["restarts"]["snapshots"], 91)
        self.assertEqual(summary["restarts"]["max_abs"]["XCON"], 0.)
        self.assertEqual(set(summary["replay"].values()), {0.})
        for backend in ("cpu", "cuda"):
            self.assertLess(summary["initial"][backend+"_p"], 3e-5)
        steps = list(rows("steps"))
        self.assertEqual([(float(r["day"]), float(r["dt"])) for r in steps], list(zip(DAYS, DURATIONS)))
        for k, limit in summary["limits"].items():
            value = max(float(r[k]) for r in steps)
            self.assertLessEqual(value, limit, k)
            self.assertEqual(value, summary["maxima"][k]["value"], k)
        self.assertAlmostEqual(float(steps[2]["flow"]), 620.979703575, places=7)
        self.assertGreater(float(steps[2]["before"])-float(steps[2]["flow"]), 24.)
        for backend in ("cpu", "cuda"):
            self.assertLess(abs(float(steps[2][backend])-float(steps[2]["flow"])), .001)
        self.assertEqual(len(report.load(RESULTS)["steps"]), 93)

    def test_candidate_cpu_replay_retains_original_gpu_and_flow_provenance(self):
        replay = data("rc1-cpu")
        ref = data("summary")
        self.assertTrue(replay["passed"])
        for key in ("rows", "limits", "reversed", "grid_states"):
            self.assertEqual(replay[key], ref[key])
        sources = replay["trajectory_sources"]
        self.assertEqual(sources["cpu"], "local replay")
        self.assertEqual(sources["cuda"], "recorded")
        self.assertEqual(sources["cuda_sha256"], data("hardware")["outputs"]["cuda"])
        self.assertEqual(sources["restart_sha256"], data("flow-matched")["output"]["SPE9.UNRST"])
        for name, limit in ref["limits"].items():
            self.assertLessEqual(replay["maxima"][name]["value"], limit)

    def test_local_replay_rejects_archive_overwrite_and_input_substitution(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            exe = folder/"unused"
            deck = folder/"SPE9.DATA"
            for destination in (RESULTS, folder/"results"):
                with self.assertRaisesRegex(ValueError, "separate output"):
                    compare.live_cpu(folder, destination, exe, deck)
            (folder/"hardware.json").write_text("{}")
            with self.assertRaisesRegex(ValueError, "original signed"):
                compare.live_cpu(folder, folder/"new", exe, deck)
            (folder/"hardware.json").write_bytes((RESULTS/"hardware.json").read_bytes())
            deck.write_bytes(b"modified")
            with self.assertRaisesRegex(ValueError, "wrong replay input"):
                compare.live_cpu(folder, folder/"new", exe, deck)

    def test_signed_connections_and_controls(self):
        perfs = defaultdict(list)
        reverse = []
        for r in rows("completions"):
            day, name = float(r["day"]), r["well"]
            perfs[day, name].append(r)
            if any(float(r["flow_"+c]) < -1e-10 for c in compare.COMP):
                reverse.append(day)
                self.assertNotEqual(name, "INJE1")
            for backend in ("cpu", "cuda"):
                self.assertEqual(any(float(r[backend+"_"+c]) < -1e-10 for c in compare.COMP),
                                 any(float(r["flow_"+c]) < -1e-10 for c in compare.COMP),
                                 (backend, day, name, r["block"]))
                if name == "INJE1":
                    self.assertLess(abs(float(r[backend+"_water"])-float(r["flow_water"])), .05)
        self.assertEqual(len(reverse), 81)
        self.assertEqual(set(reverse), set(range(310, 361, 10)))
        self.assertEqual(set(perfs), set(itertools.product(DAYS, flow._CELLS)))
        for w in rows("wells"):
            name = w["well"]
            records = perfs.pop((float(w["day"]), name))
            self.assertEqual([int(p["block"]) for p in records], flow._CELLS[name])
            for e in compare.ENGINES:
                bhp = float(w[e+"_bhp"])
                limit = 4000 if name == "INJE1" else 1000
                self.assertEqual(abs(bhp-limit) < 1e-6, w["flow_control"] == "bhp")
                if name == "INJE1":
                    self.assertAlmostEqual(bhp, 4000.)
                    self.assertLess(abs(float(w[e+"_water"])-float(w["flow_water"])), .05)
                for c in compare.COMP:
                    k = e+"_"+c
                    delta = math.fsum(float(p[k]) for p in records)-float(w[k])
                    self.assertAlmostEqual(delta, float(w[k+"_split_error"]), places=9)
                    if e != "flow":
                        self.assertLess(abs(delta), 1e-7)
        self.assertFalse(perfs)
        variant = data("crossflow")
        self.assertEqual(variant["sources"]["cpu_jsonl_sha256"], data("hardware")["outputs"]["cpu"])
        self.assertEqual(variant["matched"]["controls"]["mode_differences_vs_cpu"], 0)
        self.assertEqual(variant["closed"]["reversed_producer_completions"], 0)

    def test_crossflow_startup_and_cutback(self):
        s = data("summary")
        self.assertIs(s["producer_crossflow"], True)
        self.assertEqual(s["reversed"], {"cpu": 81, "cuda": 81})
        self.assertIs(data("hardware")["producer_crossflow"], True)
        for row in rows("steps"):
            for e in ("cpu_", "cuda_"):
                self.assertLess(float(row[e+"p"]), 12.1)
                self.assertLess(float(row[e+"head"]), 1.73)
                if 310 <= float(row["day"]) <= 360:
                    self.assertLess(float(row[e+"completion_oil"]), .51)
                    self.assertLess(float(row[e+"completion_gas"]), .74)
        self.assertEqual(s["maxima"]["cpu_p"]["block"], 3374)

    def test_signed_component_ledgers(self):
        initial = data("summary")["initial_inventory"]
        history = defaultdict(list)
        for r in rows("balances"):
            e, c = r.pop("engine"), r.pop("component")
            history[e, c].append({k: float(v) for k, v in r.items()})
        for e, c in itertools.product(compare.ENGINES, compare.COMP):
            u0 = prev = initial[e][compare.COMP.index(c)]
            for day, dt, r in zip(DAYS, DURATIONS, history[e, c], strict=True):
                self.assertEqual((day, dt), (r["day"], r["dt"]))
                scale = max(u0+r["injected"], r["produced"], 1.)
                step = r["inventory"] - prev + dt*(r["production"]-r["injection"])
                total = r["inventory"] - u0 + r["produced"] - r["injected"]
                for kind, value in (("interval", step), ("cumulative", total)):
                    self.assertEqual(value, r[kind+"_error"])
                    self.assertEqual(value/scale, r[kind+"_scaled"])
                    if e != "flow":
                        self.assertLess(abs(value/scale), 1e-8)
                prev = r["inventory"]

    def test_reject_bad_clock_cell_order_and_cumulative_transfer(self):
        s = dict(backend="flow", day=0., dt=0., wells={}, blocks=[(2, 1., 0., 0., 0., 0.)]*9000)
        with self.assertRaisesRegex(ValueError, "clock"):
            compare.alignment([s], 1., 1.)
        with self.assertRaisesRegex(ValueError, "block 1"):
            compare.alignment([s], 0., 0.)
        old = dict(inventory=[10.], produced=[0.], injected=[0.])
        new = dict(old, backend="cpu", day=1., dt=1., wells={}, production=[0.],
                   injection=[0.], injected=[1.], step_error=[0.], balance_error=[-1.])
        with self.assertRaisesRegex(ValueError, "cumulative transfer"):
            compare.ledger(new, old, [10.], 0)
