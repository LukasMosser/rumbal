"""Replay the examples in an extracted CPU archive without a checkout or site packages."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys


def run_example(root, env, script, *args):
    # Isolated mode ignores PYTHONPATH. Add only the bundled wrapper for sweep.py.
    command = [sys.executable, "-I", "-B", "-S", "-X", "utf8", "-c", """
import runpy, sys
from pathlib import Path
sys.path.insert(0, str(Path("python").resolve()))
sys.argv = sys.argv[1:]
runpy.run_path(sys.argv[0], run_name="__main__")
""", "examples/" + script, *args]
    return subprocess.check_output(command, cwd=root, env=env, encoding="utf-8", timeout=240)


def check_walkthrough(root, listing, remaining):
    notebook = json.loads((root / "examples/usage/Rumbal.ipynb").read_bytes())
    cells = [cell for cell in notebook["cells"] if cell["cell_type"] == "code"]
    names = {path.stem for path in (root / "examples").glob("*.json")} | {"vertical_flood"}
    if (len(cells) != 18 or cells[0]["id"] != "setup" or cells[0]["outputs"]
            or len(names) != len(listing) or names != {c["id"] for c in cells[1:]}):
        raise ValueError("Incomplete packaged walkthrough or missing example inputs")

    for cell, line in zip(cells[1:], listing, strict=True):
        name, title = line.split(maxsplit=1)
        if name != cell["id"] or not cell["outputs"]:
            raise ValueError(f"Missing or out-of-order notebook results for {name}")
        expected = f"\n{name}  |  {title}\n"
        for output in cell["outputs"]:
            if output["output_type"] != "stream" or output["name"] != "stdout":
                raise ValueError(f"Unexpected notebook output for {name}")
            expected += "".join(output["text"])
        if not remaining.startswith(expected):
            raise ValueError(f"Packaged {name} output differs from the notebook")
        remaining = remaining[len(expected):]
    if remaining:
        raise ValueError("Unexpected extra example output")


def check_examples(root):
    root = Path(root).resolve()
    suffix = ".exe" if os.name == "nt" else ""
    env = dict(os.environ, RUMBAL_ROOT=str(root),
               RUMBAL_BIN=str(root / "bin" / ("rumbal" + suffix)),
               RUMBAL_DARCY_BIN=str(root / "bin" / ("rumbal-darcy" + suffix)))
    listing = run_example(root, env, "usage/examples.py", "--list").splitlines()
    check_walkthrough(root, listing, run_example(root, env, "usage/examples.py"))

    sweep = csv.DictReader(run_example(root, env, "sweep.py").splitlines())
    grid = [(int(row["separator_mpa"]), int(row["step_hours"])) for row in sweep]
    if grid != [(p, t) for p in (2, 4, 6, 8, 9) for t in (24, 12, 6, 3)]:
        raise ValueError("Incomplete packaged separator sweep")

    result = json.loads(run_example(root, env, "native_optimizer.py",
                                    "--rumbal", env["RUMBAL_BIN"],
                                    "--native", env["RUMBAL_DARCY_BIN"]))
    fixtures = {p.stem for p in (root / "bench/native/cases").glob("*.json")}
    # The optimizer does not allocate multiple completions in these three cases.
    unsupported = {"vertical_lift", "vertical_flood", "selective_entry"}
    rows = result["cases"]
    passed = [row for row in rows if row["status"] == "passed"]
    if (result["backend"] != "cpu" or len(rows) != 17
            or {r["case"] for r in rows} != fixtures
            or {r["case"] for r in rows if r["status"] == "unsupported"} != unsupported
            or len(passed) != 14 or sum(r["accepted_steps"] for r in passed) != 77):
        raise ValueError("Incomplete packaged CPU optimizer replay")
    print(f"Replayed {len(listing)} examples, separator sweep and {len(passed)} CPU optimizations")
