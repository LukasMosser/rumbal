import copy
import hashlib
import json
import os
from pathlib import Path
import unittest
from unittest.mock import patch

from rumbal import native, RumbalError

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "bench/native/cases/vertical_flood"
CASE = json.loads(BASE.with_suffix(".json").read_text())
DECK = BASE.with_suffix(".DATA")


class NativeInterface(unittest.TestCase):
    def test_archived_cuda_run_covers_current_synthetic_inputs(self):
        # Recheck provenance and acceptance without launching a remote job.
        folder = ROOT / "bench/native"
        gpu = json.loads((folder / "results/cuda.json").read_text())
        cpu = json.loads((folder / "results/summary.json").read_text())
        self.assertTrue(gpu["passed"])
        self.assertIn("0 failed; 0 ignored", gpu["core"])
        self.assertEqual(set(gpu["cases"]), {c["case"] for c in cpu["cases"]})
        self.assertEqual(len(gpu["cases"]), 17)
        for key, limit in gpu["limits"].items():
            self.assertEqual(limit, cpu["limits"][key])
        for name, result in gpu["cases"].items():
            with self.subTest(case=name):
                for suffix in (".json", ".DATA"):
                    path = folder / "cases" / (name + suffix)
                    key = "rumbal/" + path.relative_to(ROOT).as_posix()
                    self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(),
                                     gpu["input_sha256"][key])
                self.assertTrue(result["passed"])
                self.assertEqual(result["maxima"].keys(), gpu["limits"].keys())
                for metric, value in result["maxima"].items():
                    self.assertGreaterEqual(value, 0.)
                    self.assertLessEqual(value, gpu["limits"][metric])
        for key in ("steps", "wells", "completions"):
            self.assertEqual(sum(c[key] for c in gpu["cases"].values()), cpu["rows"][key])

    def test_frozen_darcy_sources_match_both_hardware_runs(self):
        # A matching source pin is narrower evidence than a fresh hardware test.
        pin = json.loads((ROOT / "native/darcy-pin.json").read_text())["sha256"]
        for run, label in [("native/results/cuda.json", "input_sha256"),
                           ("spe9/results/hardware.json", "inputs")]:
            evidence = json.loads((ROOT / "bench" / run).read_text())[label]
            for name, digest in pin.items():
                if name.endswith("/tests.rs"):  # Test-only corner-grid modules
                    continue
                if name.startswith(("src/", "cuda/")) or name in ("Cargo.toml", "Cargo.lock", "build.rs"):
                    self.assertEqual(evidence["darcy/" + name], digest, (run, name))

    def test_gpu_must_be_explicit_and_reported(self):
        with patch.object(native.subprocess, "run") as call:
            with self.assertRaises(ValueError):
                native.run(CASE, DECK, backend="unknown")
            call.assert_not_called()
            call.return_value.returncode = 0
            call.return_value.stdout = json.dumps(dict(kind="native_production", schema_version=1, backend="cpu"))
            with self.assertRaisesRegex(RumbalError, "backend"):
                native.run(CASE, DECK, backend="cuda")
            call.assert_called_once()
            self.assertEqual(call.call_args.args[0][-2:], ["--backend", "cuda"])

    @unittest.skipUnless(os.environ.get("RUMBAL_DARCY_BIN"), "set RUMBAL_DARCY_BIN")
    def test_full_schedule_in_one_process(self):
        case = copy.deepcopy(CASE)
        self.assertTrue(native.validate(case, DECK)["valid"])
        with patch.object(native.subprocess, "run", wraps=native.subprocess.run) as call:
            report = native.run(case, DECK)
        call.assert_called_once()
        self.assertEqual(case, CASE)
        self.assertEqual(len(report["states"]), 6)
        for s in report["states"]:
            self.assertGreater(s["trials"], 1)
            self.assertEqual(len(s["wells"]["IW"]["completions"]), 2)
            self.assertAlmostEqual(s["injected_sm3"]["oil"], 0.)
        self.assertAlmostEqual(report["states"][-1]["wells"]["IW"]["bhp_pa"],
                               case["schedule"][-1]["injectors"][0]["max_bhp_pa"])
        case["schedule"][-1]["injectors"] = []
        with self.assertRaisesRegex(RumbalError, "injector"):
            native.run(case, DECK)
