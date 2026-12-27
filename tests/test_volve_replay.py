"""Exercise replay transactions with synthetic one-cell Flow and Darcy results."""
from array import array
from contextlib import redirect_stdout
import csv
from importlib.util import find_spec
from io import StringIO
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from bench.volve import replay


def report(day):
    return dict(TIME=day, FPR=200., FOIP=100.-day, FWIP=500., FGIP=1000.,
                FOPT=day, FWPT=0., FGPT=0., FWIT=0., FGIT=0., FWIR=0.,
                FOPR=1., FWPR=0., FGPR=0., WBHP_P=195., WOPR_P=1.,
                WWPR_P=0., WGPR_P=0., WWIR_P=0.)


def restart(step, day):
    h = [0]*35
    h[2] = 1
    h[8:12] = [1, 1, 1, 1]
    h[16:18] = [1, 1]
    h[24], h[27] = 5, 1
    h[32], h[34] = 6, 35
    return dict(SEQNUM=array("i", [step]), DOUBHEAD=array("d", [day]), INTEHEAD=array("i", h),
                PRESSURE=array("f", [200.]), SWAT=array("f", [.25]), SGAS=array("f", [0.]),
                RS=array("f", [100.]), ZWEL=["P"], IWEL=array("i", [0]*4+[1]),
                ICON=array("i", [1, 1, 1, 1, 0, 1]), XCON=array("d", [1.]+[0.]*33+[195.]))


def darcy(stop, snapshots, checkpoint, metal=False):
    snapshots.mkdir()
    rows = []
    for day in ([.25, .5, 1.] if stop == 1 else [2.]):
        row = dict(report(day), report=day == stop, FOIP=100.-day+(stop-1)*.25,
                   completions=[dict(well="P", ijk=[1, 1, 1], pressure_bara=194.,
                                     rates=[1., 0., 0.])])
        rows.append(row)
        if day != .25:
            (snapshots/f"day-{day}.csv").write_text("global,pressure,sw,sg,rs\n0,201,.25,0,100\n")
    checkpoint.write_bytes(replay.HEADER.pack(b"DRCMET03", stop, 1, stop, 1., 0., 0.,
                                             stop, 0., 0., 0., 0., 0.) + bytes(13*8))
    history = dict(accepted=len(rows), reports=rows, active=1)
    if metal:
        history["metal_products"] = 5
    return history


class ReplayChecks(unittest.TestCase):
    def test_checkpoint_must_match_day_and_cumulative_volumes(self):
        with TemporaryDirectory() as name:
            p = Path(name)/"state.chk"
            last = darcy(1, Path(name)/"samples", p)["reports"][-1]
            replay.check_checkpoint(p, 1, 1., last, 1)
            for args in [(2, 1., last), (1, 2., last), (1, 1., dict(last, FWIT=1.))]:
                with self.assertRaisesRegex(ValueError, "checkpoint disagrees"):
                    replay.check_checkpoint(p, *args, 1)
            p.write_bytes(p.read_bytes()[:-8])
            with self.assertRaisesRegex(ValueError, "Truncated"):
                replay.check_checkpoint(p, 1, 1., last, 1)

    def test_missing_endpoint_and_unordered_darcy_are_rejected(self):
        with TemporaryDirectory() as name:
            work = Path(name)
            h = darcy(1, work/"states", work/"checkpoint")
            def validate(snapshots):
                return replay.validate_run(h, "cpu", 1, [0., 1.], [.5, 1.], snapshots)
            with self.assertRaisesRegex(ValueError, "snapshot"):
                validate([1.])
            h["reports"][0]["TIME"] = .5
            with self.assertRaisesRegex(ValueError, "unordered"):
                validate([.5, 1.])

    def test_space_guard_retains_reserve(self):
        with patch.object(replay.shutil, "disk_usage", return_value=SimpleNamespace(free=1 << 30)):
            with self.assertRaisesRegex(OSError, "Insufficient"):
                replay.check_space(Path("."), 1, 1)


@unittest.skipUnless(find_spec("numpy") and find_spec("fcntl"), "Replay needs NumPy and POSIX locking")
class Transactions(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.work = self.root/"work"
        self.args = replay.parse(["--backend", "cpu", "--through", "2"])
        self.args.work = self.work
        self.args.calendar = self.root/"calendar.json"
        self.args.calendar.write_text(json.dumps(dict(reports=2, dates=[
            "2020-01-01", "2020-01-02", "2020-01-03"])))
        self.args.solver = self.root/"binary"
        self.args.deck = self.root/"RUN.DATA"
        self.args.solver.write_bytes(b"example binary")
        self.args.deck.write_bytes(b"example deck")
        self.times = [0., .5, 1., 2.]
        self.rows = [report(d) for d in self.times]
        self.states = [restart(n, t) for n, t in enumerate(self.times, 1)]
        self.replace(replay.fc, "vectors", return_value={"GRIDHEAD": [1, 1, 1, 1], "ACTNUM": [1]})
        self.replace(replay.fc, "summary", side_effect=lambda _, t: [r for r in self.rows if r["TIME"] <= t])
        self.replace(replay.fc, "restarts",
                     side_effect=lambda _, t: (r for r in self.states if r["DOUBHEAD"][0] <= t))
        self.replace(replay.shutil, "disk_usage", return_value=SimpleNamespace(free=4 << 30))
        self.run_solver = self.replace(subprocess, "run", side_effect=self.solve)

    def replace(self, module, name, **kwargs):
        mocked = patch.object(module, name, **kwargs)
        self.addCleanup(mocked.stop)
        return mocked.start()

    def replay(self):
        with redirect_stdout(StringIO()):
            replay.replay(self.args)

    def solve(self, cmd, stdout, env, check):
        def arg(flag):
            return cmd[cmd.index(flag)+1]
        self.assertTrue(check)
        self.assertEqual(env["DARCY_AMG_THREADS"], "3")
        self.assertIn("--completion-history", cmd)
        stop = int(arg("--intervals"))
        endpoints = [float(x) for x in arg("--endpoints").read_text().split()]
        self.assertEqual(endpoints, [d for d in self.times if 0 < d <= stop])
        self.assertEqual("--restart" in cmd, stop > 1)
        if stop > 1:
            self.assertTrue(arg("--restart").is_file())
        json.dump(darcy(stop, arg("--endpoint-snapshots"), arg("--checkpoint"),
                        "--metal" in cmd), stdout)

    def test_local_resume_keeps_cutbacks_and_original_balance_anchor(self):
        self.args.backend = "metal"
        self.args.through = 1
        self.replay()
        first = self.work/"report-0001"
        with (first/"coverage.csv").open() as stream:
            self.assertEqual([r["paired"] for r in csv.DictReader(stream)], ["False", "True", "True"])
        self.args.through = 2
        self.replay()
        self.replay()
        self.assertEqual(self.run_solver.call_count, 2)
        self.assertIn("--metal", self.run_solver.call_args.args[0])
        second = self.work/"report-0002"
        self.assertEqual(list(self.work.rglob("*.chk")), [second/"state.chk"])
        self.assertFalse(list(self.work.rglob("day-*.csv")))
        with (second/"balance.csv").open() as stream:
            oil = next(csv.DictReader(stream))
        self.assertEqual(float(oil["start_day"]), .5)
        self.assertEqual(float(oil["darcy_sm3"]), .25)
        self.assertEqual(float(oil["flow_sm3"]), 0.)
        with (second/"completions.csv").open() as stream:
            self.assertEqual(float(next(csv.DictReader(stream))["delta_pressure_bara"]), -1.)

    def test_two_chunk_import_and_plan_never_launch_a_solver(self):
        self.args.seed = self.root
        for n, stem in enumerate(("cpu", "cpu-2"), 1):
            h = darcy(n, self.root/f"{stem}-states", self.root/f"{stem}.chk")
            (self.root/f"{stem}.json").write_text(json.dumps(h))
        self.args.plan = True
        self.replay()
        self.assertFalse(list(self.work.glob("report-*")))
        self.args.plan = False
        self.replay()
        self.run_solver.assert_not_called()
        self.assertEqual(len(list(self.work.glob("report-*"))), 2)
        self.assertTrue((self.root/"cpu.chk").exists())
        self.assertTrue((self.root/"cpu-2.chk").exists())

    def test_failure_preserves_previous_commit_and_tampering_blocks_resume(self):
        self.args.through = 1
        self.replay()
        self.args.through = 2
        first = self.work/"report-0001"/"state.chk"
        original = first.read_bytes()
        self.run_solver.side_effect = subprocess.CalledProcessError(1, "synthetic")
        with self.assertRaises(subprocess.CalledProcessError):
            self.replay()
        self.assertEqual(first.read_bytes(), original)
        self.assertFalse((self.work/"report-0002").exists())
        self.rows[1]["FPR"] += 1.
        with self.assertRaisesRegex(ValueError, "Different replay"):
            self.replay()
        self.rows[1]["FPR"] -= 1.
        first.write_bytes(original+b"unexpected")
        with self.assertRaisesRegex(ValueError, "Changed Darcy"):
            self.replay()
        self.assertEqual(self.run_solver.call_count, 2)

    def test_missing_restart_or_summary_stops_before_solving(self):
        del self.states[-1]
        with self.assertRaisesRegex(ValueError, "Incomplete Flow"):
            self.replay()
        del self.rows[-1]
        with self.assertRaisesRegex(ValueError, "Incomplete Flow"):
            self.replay()
        self.run_solver.assert_not_called()

    def test_limit_and_missing_seed_never_start_a_solver(self):
        self.args.max_endpoints = 1
        with self.assertRaisesRegex(ValueError, "simultaneous snapshots"):
            self.replay()
        self.args.seed = self.root
        with self.assertRaises(FileNotFoundError):
            self.replay()
        self.run_solver.assert_not_called()
        self.assertFalse(list(self.work.glob("report-*")))

    def test_backend_or_metric_changes_invalidate_a_journal(self):
        self.args.through = 1
        self.replay()
        self.args.backend = "metal"
        with self.assertRaisesRegex(ValueError, "Different replay"):
            self.replay()
        self.args.backend = "cpu"
        (self.work/"report-0001"/"balance.csv").write_text("wrong")
        with self.assertRaisesRegex(ValueError, "Changed metrics"):
            self.replay()
        self.assertEqual(self.run_solver.call_count, 1)
