"""Offline fault injection for the packaged CPU audit. No Darcy build required."""
import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from bench.qualification import native

ROOT = Path(__file__).resolve().parents[1]


class NativeQualification(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.case = json.loads((ROOT / (native.BASE + ".json")).read_bytes())
        refs = json.loads((ROOT / "bench/native/results/reference.json").read_bytes())
        cls.reference = refs["vertical_flood"]
        cls.version = cls.reference["engine_version"]

    def check(self, report):
        return native.verify(self.case, report, self.version)

    def test_reference_and_exact_schedule(self):
        metrics = self.check(self.reference)
        self.assertLess(metrics["field_balance_sm3"], 1e-6)
        self.assertLess(metrics["completion_rate_sm3_s"], 1e-11)
        report = copy.deepcopy(self.reference)
        report["states"].pop()
        with self.assertRaisesRegex(ValueError, "six accepted"):
            self.check(report)
        for key in ("dt_s", "time_s"):
            report = copy.deepcopy(self.reference)
            report["states"][2][key] -= 1
            with self.assertRaises(ValueError):
                self.check(report)

    def test_control_clock_component_and_cell_corruption(self):
        edits = [
            ("backend", "cuda"),
            ("engine_version", "0.0.0-bad"),
            ("states/1/modes/P1", "shut"),
            ("states/2/gathering/separator/pressure_pa", 3e6),
            ("states/3/wells/IW/bhp_pa", 25e6),
            ("states/4/wells/IW/bhp_pa", 24e6),
            ("states/4/wells/P1/completions/0/block", 3),
            ("states/5/injected_sm3/water", 1000),
            ("states/2/blocks/1/pressure_pa", 20e6),
            ("states/4/wells/IW/completions/1/rate_sm3_s/water", 1.0),
            ("states/2/gathering/separator/oil_sm3_s/oil", 0),
            ("states/0/balance_error_sm3/oil", 1e-3),
            ("states/0/trials", float("inf")),
        ]
        for path, value in edits:
            with self.subTest(path=path):
                report = copy.deepcopy(self.reference)
                node = report
                *parents, key = path.split("/")
                for part in parents:
                    node = node[int(part)] if isinstance(node, list) else node[part]
                node[key] = value
                with self.assertRaises(ValueError):
                    self.check(report)

    def test_equal_and_opposite_completion_changes_hide_from_the_well_total(self):
        report = copy.deepcopy(self.reference)
        perf = report["states"][-1]["wells"]["IW"]["completions"]
        for p, delta in zip(perf, [1e-6, -1e-6], strict=True):
            p["rate_sm3_s"]["water"] += delta
            p["volume_sm3"]["water"] += delta * native.DT
        with self.assertRaisesRegex(ValueError, "completion_rate"):
            self.check(report)

    def test_version_pin_and_python_checks_are_mandatory(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            for path in ("bin", "native", "bench/native/cases", "python/rumbal"):
                (root / path).mkdir(parents=True, exist_ok=True)
            for path in ("bin/rumbal-darcy", "bin/rumbal-darcy.exe", "python/rumbal/native.py",
                         "python/rumbal/__init__.py"):
                (root / path).write_bytes(b"fixture")
            for suffix in (".DATA", ".json"):
                path = native.BASE + suffix
                (root / path).write_bytes((ROOT / path).read_bytes())
            pin = "a" * 40
            (root / "native/darcy-pin.json").write_text(json.dumps({"commit": pin}))
            (root / "build.json").write_text(json.dumps(dict(tag="v" + self.version, darcy_commit=pin)))
            checked = dict(valid=True, schema_version=1, kind="native_production", backend="cpu",
                           engine_version=self.version)
            calls = [
                f"rumbal-darcy {self.version}".encode(),
                native.canonical(checked), native.canonical(checked),
                native.canonical(self.reference), native.canonical(self.reference),
            ]
            with patch.object(native, "invoke", side_effect=calls):
                evidence = native.audit(root)
                self.assertEqual(evidence["verification"], "passed")
                self.assertEqual(evidence["steps"], 6)
                self.assertEqual(evidence["injector_controls"], list(native.CONTROLS))
            for index, bad in (
                (0, b"rumbal-darcy 99.0.0"),
                (1, native.canonical(dict(checked, engine_version="99.0.0"))),
                (2, native.canonical(dict(checked, valid=False))),
                (3, native.canonical(dict(self.reference, engine_version="99.0.0"))),
                (4, native.canonical(dict(self.reference, states=[]))),
            ):
                with self.subTest(index=index):
                    corrupted = calls.copy()
                    corrupted[index] = bad
                    with patch.object(native, "invoke", side_effect=corrupted):
                        with self.assertRaises(ValueError):
                            native.audit(root)
            (root / "native/darcy-pin.json").write_text(json.dumps({"commit": "b"*40}))
            with self.assertRaisesRegex(ValueError, "revision mismatch"):
                native.audit(root)
