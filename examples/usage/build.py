"""Run the worked examples. Write the guide and notebook, or check them in memory."""

import argparse
import ast
from contextlib import redirect_stdout
from difflib import unified_diff
import html
from html import escape
import inspect
import io
import json
import math
from pathlib import Path
import re
from string import Template
import subprocess
import sys
import textwrap

import examples as demos


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
NATIVE = "vertical_flood"
CHAPTER = {
    "gas": "gas",
    "gas_history": "gas",
    "oil_balance": "oil-balance",
    "black_oil": "tank",
    "connected_black_oil": "connected",
    "lift": "liquid",
    "well": "liquid",
    "multiphase_lift": "traverse",
    "thermal_lift": "traverse",
    "completion_rates": "darcy-production",
    "network": "network",
    "gathering": "gathering",
    "surface": "surface",
    "production": "production",
    NATIVE: "native",
    "history_match": "history",
    "optimize": "integration",
}
GROUPS = {
    "gas": "Reservoirs",
    "lift": "Wells and tubing",
    "network": "Networks and production",
    "history_match": "Calibration and decisions",
}

INTRO = """Run the setup once, then choose any case. Each section validates a synthetic input, runs the solver and extracts engineering results. The thermal and isothermal traverses share the multiphase_lift model. The Darcy waterflood uses a second executable and a reservoir deck.

Use Python 3.10 or later. An extracted platform archive already contains both CPU executables. Open examples/usage/Rumbal.ipynb in Jupyter or run the Python script from the archive root. If the notebook or script is elsewhere, set RUMBAL_ROOT to the absolute path of the extracted archive or matching source checkout before starting Python.

The JSON interface uses absolute pressures in Pa, time in seconds and rates per second. Sm³ means standard cubic metres on the case’s component basis. One day is 86,400 seconds and one MPa is 1,000,000 Pa. The Darcy deck uses FIELD units and its adapter reports SI.

These are reproducible synthetic checks. Independent field qualification remains open."""
QUICK_START = """python3 examples/usage/examples.py --list
python3 examples/usage/examples.py production vertical_flood
python3 examples/usage/examples.py"""
BUILD = """cargo build --release --locked
cargo build --release --locked --manifest-path native/Cargo.toml --target-dir target"""
RUST = "cargo run --release --locked --example usage"
WORKFLOWS = (
    "Sweep separator settings and timestep sizes, then replay an optimized waterflood "
    "with the native CPU adapter. Run from the archive or checkout root."
)
SOLVERS = """export PYTHONPATH="$PWD/python"
solvers="$PWD/target/release"
if [ -f build.json ]; then solvers="$PWD/bin"; fi
export RUMBAL_BIN="$solvers/rumbal"
export RUMBAL_DARCY_BIN="$solvers/rumbal-darcy"
"""
EXTRA = SOLVERS + """python3 examples/sweep.py
python3 examples/native_optimizer.py --case waterflood"""
REPLAY = SOLVERS + """cargo build --locked --manifest-path native/vendor/darcy/Cargo.toml --bin darcy --target-dir target
export DARCY_BIN="$PWD/target/debug/darcy"
python3 -m rumbal.darcy examples/darcy/dead_oil.DATA.in
base=bench/production/cases/shared_manifold
python3 -m rumbal.production "$base.json" "$base.DATA.in" """
CUDA = (
    "Use the CUDA toolkit on a compatible NVIDIA host. Change both backend arguments "
    'in the Python waterflood example to "cuda". The saved examples use CPU.'
)
GPU = """cargo build --release --locked --manifest-path native/Cargo.toml --target-dir target --features cuda
base=bench/native/cases/vertical_flood
target/release/rumbal-darcy run "$base.json" "$base.DATA" --backend cuda"""


def read(path):
    return path.read_text(encoding="utf-8")


def run(*args):
    return subprocess.check_output(args, cwd=ROOT, text=True, encoding="utf-8", timeout=120)


def solve_original(name, path):
    """Display the same argument lists that we run. Compare file and stdin interfaces."""
    case = json.loads(read(ROOT / path))
    commands = []
    for action in ("validate", "run"):
        if name == NATIVE:
            deck = path.with_suffix(".DATA")
            args = [
                "target/release/rumbal-darcy",
                action,
                path.as_posix(),
                deck.as_posix(),
                "--backend",
                "cpu",
            ]
            result = getattr(demos.native, action)(case, deck, binary=demos.DARCY, backend="cpu")
        else:
            args = ["target/release/rumbal", action, path.as_posix()]
            result = getattr(demos.rumbal, action)(case, binary=demos.ENGINE)
        commands.append(" ".join(args))
        if json.loads(run(*args)) != result or (action == "validate" and not result["valid"]):
            raise ValueError(f"CLI and Python disagree or validation failed for {name} {action}")
    return "\n".join(commands), result


def rust_example(states):
    result = run(*RUST.split())
    expected = "".join(
        f"Day {s['time_s'] / demos.DAY:.0f}   cumulative oil {s['exported_sm3']['oil']:.2f} Sm³\n"
        for s in states
    )
    if result != expected:
        raise ValueError("The Rust example differs from the CLI production history")
    return box(RUST) + box(read(HERE / "main.rs")) + box(result, "answer")


def box(value, kind="code"):
    return (
        f'<div class="box {kind}"><pre>{escape(value.rstrip(), quote=False)}</pre>'
        '<button type="button" aria-label="Copy to clipboard">Copy</button></div>\n'
    )


def more(label, body):
    return f"<details><summary>{escape(label)}</summary>{body}</details>\n"


def trend(states):
    case = demos.load("production")
    flat = [{**p, "separator_pressure_pa": 3 * demos.MPA} for p in case["schedule"]]
    other = demos.solve({**case, "schedule": flat})["states"]
    delta = other[-1]["exported_sm3"]["oil"] - states[-1]["exported_sm3"]["oil"]
    svg = (
        "<figure><figcaption>Field oil rate · Sm³/day</figcaption>"
        '<svg viewBox="0 0 690 220" role="img" aria-label="Field oil rates for the scheduled and constant separator pressures.">'
        '<rect x="276" y="14" width="248" height="164" fill="#f6e9d8"/>'
    )
    for n in range(60, 81, 5):
        y = 177 - (n - 60) * 8
        svg += f'<path d="M44 {y}H660" stroke="#dce3e2"/><text x="8" y="{y + 4}">{n}</text>'
    for i in range(len(states)):
        svg += f'<text x="{64 + 83 * i}" y="203" text-anchor="middle">Day {i + 1}</text>'
    for data, label, color in [
        (other, "Constant 3 MPa", "#7470b1"),
        (states, "Scheduled", "#006d5b"),
    ]:
        rates = [sum(w["oil"] for w in s["rates_sm3_s"].values()) * demos.DAY for s in data]
        xy = [(64 + i * 83, 177 - (q - 60) * 8) for i, q in enumerate(rates)]
        points = " ".join(f"{x},{y:.2f}" for x, y in xy)
        svg += f'<polyline fill="none" stroke-width="3" stroke="{color}" points="{points}"/>'
        for i, ((x, y), q) in enumerate(zip(xy, rates, strict=True)):
            svg += (
                f'<circle cx="{x}" cy="{y:.2f}" r="4.5" fill="{color}" stroke="white">'
                f"<title>{label} · day {i + 1} · {q:.2f} Sm³/day</title></circle>"
            )
    return (
        svg + '</svg><span class="key">● Scheduled 3 → 5 → 3 MPa</span> &nbsp; '
        '<span class="flat">● Constant 3 MPa</span><p>Shading marks days 4–6. '
        f"Holding at 3 MPa changed eight-day oil export by <b>{delta:+.2f} Sm³</b>.</p></figure>"
    )


def shell(command):
    fence = chr(96) * 3
    return f"\n\n{fence}sh\n{command.rstrip()}\n{fence}"


def generate():
    if Path.cwd() != ROOT or demos.ROOT != ROOT:
        raise ValueError("Run from the repository root with RUMBAL_ROOT unset")
    cases = {p.stem for p in (ROOT / "examples").glob("*.json")} | {NATIVE}
    if cases != demos.DEMOS.keys() or cases != CHAPTER.keys():
        raise ValueError("Each example must have a demo and a model chapter")
    version = "v" + run(demos.ENGINE, "--version").split()[1]
    url = f"https://github.com/LukasMosser/rumbal/blob/{version}/"
    runner = (sys.executable, HERE / "examples.py")
    listing = run(*runner, "--list").splitlines()
    if [line.split()[0] for line in listing] != list(demos.DEMOS):
        raise ValueError("The example runner lists the wrong cases")
    # Extract setup and function bodies from the runnable script without copying code.
    source = read(HERE / "examples.py")
    lines = source.splitlines()
    nodes = ast.parse(source).body
    functions = {node.name: node for node in nodes if isinstance(node, ast.FunctionDef)}
    setup = "\n".join(lines[nodes[0].end_lineno : functions["solve"].end_lineno]).strip()
    cells = []

    def cell(name, text, output=None):
        data = dict(cell_type="markdown", id=name, metadata={}, source=text.splitlines(True))
        if output is not None:
            data.update(
                cell_type="code",
                execution_count=1 + len(cells) // 2,
                outputs=[dict(output_type="stream", name="stdout", text=output.splitlines(True))]
                if output
                else [],
            )
        cells.append(data)

    cell(
        "intro",
        f"# Rumbal · Worked examples · {version}\n\n"
        + INTRO
        + "\n\n### Run from an extracted archive"
        + shell(QUICK_START)
        + "\n\nOn Windows use `python` in place of `python3`."
        + "\n\n### Build from the examples ZIP or a source checkout"
        + shell(BUILD)
        + "\n\nRun shell commands from the project root. Run the Python setup below, then any example independently.",
    )
    cell("setup", setup, "")
    nav = '<a href="#start">Setup</a>'
    sections = []
    outputs = {}
    for i, (name, fn) in enumerate(demos.DEMOS.items(), 1):
        title, desc = inspect.getdoc(fn).split("\n\n", 1)
        desc = desc.replace("\n", " ")
        node = functions[fn.__name__]
        code = textwrap.dedent("\n".join(lines[node.body[0].end_lineno : node.end_lineno])).strip()
        path = Path("bench/native/cases" if name == NATIVE else "examples") / f"{name}.json"
        doc = f"docs/{CHAPTER[name]}.md"
        if not (ROOT / doc).is_file():
            raise FileNotFoundError(doc)
        commands, report = solve_original(name, path)
        packaged = commands.replace("target/release/", "bin/")
        buf = io.StringIO()
        with redirect_stdout(buf):
            fn()
        summary = buf.getvalue()
        outputs[name] = f"\n{name}  |  {title}\n{summary}"
        title = title.removesuffix(".")
        cell(
            name + "-notes",
            f"## {i}  {title}\n\n{desc}\n\n[Input file]({url}{path.as_posix()}) · [Model notes]({url}{doc})"
            + "\n\n**Platform archive**"
            + shell(packaged)
            + "\n\n**Source build**"
            + shell(commands),
        )
        cell(name, code, summary)
        if name in GROUPS:
            nav += f"<h3>{GROUPS[name]}</h3>"
        nav += f'<a href="#{name}"><span>{i:02}</span>{name}</a>\n'
        section = (
            f'<section id="{name}"><small>{i:02} &nbsp; / &nbsp; {name}</small>'
            f"<h2>{escape(title)}</h2><p>{escape(desc)}</p>\n"
        )
        if name == "production":
            section += trend(report["states"])
            rust = rust_example(report["states"])
        section += (
            "<h4>Command line · platform archive</h4>"
            + box(packaged)
            + "<h4>Command line · source build</h4>"
            + box(commands)
            + '<h4>Python &nbsp;·&nbsp; <a href="#start">Setup</a></h4>'
            + box(code)
            + "<h4>Observed result</h4>"
            + box(summary, "answer")
        )
        section += more("Input file · " + path.as_posix(), box(read(path)))
        if name == NATIVE:
            section += more(
                "Darcy deck · vertical_flood.DATA", box(read(path.with_suffix(".DATA")))
            )
        section += more(
            "Full JSON report for the original input",
            box(json.dumps(report, indent=1, allow_nan=False), "report"),
        )
        section += f'<p><a href="{url}{doc}">Derivation and limits ↗</a></p></section>\n'
        sections.append(section)
    for selection in ([], ["production", NATIVE]):
        expected = "".join(outputs[name] for name in selection or demos.DEMOS)
        if run(*runner, *selection) != expected:
            raise ValueError(f"The example runner differs from individual demos for {selection}")
    cell(
        "extras",
        "## Additional entry points\n\nWith Rust installed, run the typed example from the archive or checkout root."
        + shell(RUST)
        + "\n\n"
        + WORKFLOWS
        + shell(EXTRA)
        + "\n\n### Build standalone Darcy and run both replay adapters"
        + shell(REPLAY)
        + "\n\n### Build CUDA on a compatible host\n\n"
        + CUDA
        + shell(GPU),
    )
    notebook = dict(
        cells=cells,
        nbformat=4,
        nbformat_minor=5,
        metadata=dict(
            kernelspec=dict(display_name="Python 3", language="python", name="python3"),
            language_info=dict(name="python"),
        ),
    )
    nav += '<h3>More interfaces</h3><a href="#extra">Rust, replay and CUDA</a>'
    page = Template(read(HERE / "guide.html.in")).substitute(
        count=len(cases),
        version=version,
        nav=nav,
        content="".join(sections),
        intro="".join(f"<p>{escape(p)}</p>" for p in INTRO.split("\n\n")),
        quick_start=box(QUICK_START),
        build=box(BUILD),
        setup=box(setup),
        rust=rust,
        workflows=WORKFLOWS,
        extra=box(EXTRA),
        replay=box(REPLAY),
        cuda=CUDA,
        gpu=box(GPU),
    )
    return json.dumps(notebook, ensure_ascii=False, indent=1) + "\n", page


def compare_report(saved, current, path):
    """Allow platform roundoff only inside the unrounded report JSON."""
    if type(saved) is type(current):
        if isinstance(current, dict) and saved.keys() == current.keys():
            for key, item in current.items():
                compare_report(saved[key], item, f"{path}/{key}")
            return
        if isinstance(current, list) and len(saved) == len(current):
            for i, item in enumerate(current):
                compare_report(saved[i], item, f"{path}/{i}")
            return
        if isinstance(current, float) and math.isclose(saved, current, rel_tol=1e-9, abs_tol=1e-7):
            return
        if current == saved:
            return
    raise ValueError(f"Report changed at {path}: {str(saved)[:100]} -> {str(current)[:100]}")


def check_text(path, current):
    saved = read(path)
    if path.suffix == ".html":
        # Compare each full report numerically. All other content must match exactly.
        pattern = re.compile(r'<div class="box report"><pre>(.*?)</pre>', re.DOTALL)
        for name, old, new in zip(
            demos.DEMOS, pattern.findall(saved), pattern.findall(current), strict=True
        ):
            compare_report(json.loads(html.unescape(old)), json.loads(html.unescape(new)), name)
        saved = pattern.sub("", saved)
        current = pattern.sub("", current)
    if saved != current:
        diff = unified_diff(
            saved.splitlines(True), current.splitlines(True), "saved", "actual", n=1
        )
        raise ValueError(
            f"{path.name} is stale. Run python3 examples/usage/build.py\n{''.join(diff)[:1500]}"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify saved files without writing")
    check = parser.parse_args().check
    notebook, page = generate()
    for path, content in [(HERE / "Rumbal.ipynb", notebook), (HERE / "index.html", page)]:
        if check:
            check_text(path, content)
        else:
            path.write_text(content, encoding="utf-8", newline="\n")
        print("Verified" if check else "Wrote", path.name, "with", len(demos.DEMOS), "examples")
