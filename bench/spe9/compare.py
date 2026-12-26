"""Audit every SPE9 accepted interval from OPM Flow and both native Darcy backends."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
if __name__ == "__main__":
    sys.path.insert(0, str(ROOT))

from bench.spe9 import flow

ENGINES = ("flow", "cpu", "cuda")
PAIRS = (("cpu", 0, 1), ("cuda", 0, 2), ("pair", 1, 2))
COMP = ("oil", "water", "gas")
CELL = ("p", "sw", "sg", "so", "rs")
PAIR_LIMIT = dict(p=1e-4, sw=1e-7, sg=1e-7, so=1e-7, rs=1e-7, bhp=1e-4,
                  head=1e-4, relative_volume=1e-8)
PAIR_LIMIT.update({obj+"_"+c: 1e-4 for obj in ("well", "completion") for c in COMP})
LIMITS = {"cpu_cuda": PAIR_LIMIT, "darcy_scaled_closure": 1e-8,
          "injection_stb_day": 0.05, "injection_completion_stb_day": 0.05}


def require(test, message):
    if not test:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as src:
        for b in iter(lambda: src.read(1048576), b""):
            h.update(b)
    return h.hexdigest()


def read_native(path, backend):
    with path.open() as src:
        for line in src:
            s = json.loads(line)
            require(s["backend"] == backend, "wrong backend")
            yield s


def alignment(rows, day, dt):
    for engine, s in zip(ENGINES, rows, strict=True):
        require(s["day"] == day and s["dt"] == dt and s["backend"] == engine,
                f"{engine} clock or backend mismatch at {day}")
        require(len(s["blocks"]) == 9000, f"wrong grid size on {day}")
        require(s["wells"].keys() == rows[0]["wells"].keys(), f"well set at {day}")
        for g, (idx, p, sw, sg, rs, rv) in enumerate(s["blocks"], 1):
            if (idx != g or not all(map(math.isfinite, (p, sw, sg, rs, rv))) or p <= 0 or rv != 0
                    or (engine != "flow" and (sw < 0 or sg < 0 or sw + sg > 1 + 1e-12))):
                raise ValueError(f"invalid {engine} state at day {day} block {g}")
        require(len(s["wells"]) == (26 if day else 0), f"missing wells at {day}")


def ledger(s, prev, first, i):
    """Two independent residuals. Use actual rates for the interval and totals for history."""
    dt = s["dt"]
    u, q, a, produced, injected = (s[k][i] for k in (
        "inventory", "production", "injection", "produced", "injected"))
    step = u - prev["inventory"][i] + dt*(q-a)
    total = u - first[i] + produced - injected
    scale = max(first[i]+injected, produced, 1.)
    result = dict(inventory=u, production=q, injection=a, produced=produced, injected=injected,
                  interval_error=step, cumulative_error=total,
                  interval_scaled=step/scale, cumulative_scaled=total/scale)
    require(all(map(math.isfinite, result.values())), "nonfinite component balance")
    for direction, label, rate, amount in [(False, "produced", q, produced), (True, "injected", a, injected)]:
        wells = math.fsum(w["rate"][i] for w in s["wells"].values() if w["injector"] == direction)
        require(abs(wells-rate) < 1e-7, f"field rate disagrees with wells on {s['day']}")
        result[label+"_increment_error"] = amount - prev[label][i] - dt*rate
        if s["backend"] != "flow":
            require(abs(result[label+"_increment_error"]) < 1e-6, "incorrect cumulative transfer")
    if s["backend"] != "flow":
        require(abs(s["step_error"][i]-step) < scale*1e-12 and
                abs(s["balance_error"][i]-total) < scale*1e-12, "inconsistent Darcy ledger")
    return result


def fields(rows, step, detail):
    cols = [s["blocks"] for s in rows]
    # The fully active grid and block order were checked in alignment.
    values = [[list(v) for v in zip(*blocks)] for blocks in cols]
    for col in values:
        col[0] = [1.-w-g for w, g in zip(col[2], col[3])]
    for k, j in zip(CELL, (1, 2, 3, 0, 4)):
        for label, a, b in PAIRS:
            delta = [abs(x-y) for x, y in zip(values[a][j], values[b][j])]
            key = label+"_"+k
            step[key] = max(delta)
            step[key+"_block"] = 1+delta.index(step[key])
    if detail:
        for g, triple in enumerate(zip(*cols), 1):
            detail.writerow([step["day"], g, *(v for _, p, w, gas, rs, _ in triple
                                              for v in (p, w, gas, 1.-w-gas, rs))])


def wells(rows, step, tables):
    day = step["day"]
    for label, _, _ in PAIRS:
        for key in ("bhp", "head", "injection_completion",
                    *(obj+"_"+c for obj in ("well", "completion") for c in COMP)):
            step[label+"_"+key] = 0.
    step["reverse_connections"] = 0
    for engine in ENGINES[1:]:
        step[engine+"_reverse_connections"] = 0
    for engine in ENGINES:
        for c in COMP:
            step[engine+"_allocation_"+c] = 0.
    for name, expected in flow._CELLS.items():
        ws = [s["wells"][name] for s in rows]
        well = dict(day=day, well=name, flow_control="bhp" if ws[0]["bhp_limited"] else "rate")
        for engine, w in zip(ENGINES, ws):
            require(w["injector"] == (name == "INJE1") and w["bhp"] > 0,
                    f"invalid direction/BHP for {name}")
            require([p["block"] for p in w["completions"]] == expected, f"completion IDs in {name}")
            margin = 4000.-w["bhp"] if w["injector"] else w["bhp"]-1000.
            require(margin >= -1e-6 and (abs(margin) <= 1e-6) == ws[0]["bhp_limited"],
                    f"{engine} BHP constraint or control mismatch for {name} at {day}")
            well[engine+"_bhp"] = w["bhp"]
            for i, c in enumerate(COMP):
                q = w["rate"][i]
                delta = math.fsum(p["rate"][i] for p in w["completions"])-q
                require(math.isfinite(delta) and math.isfinite(w["bhp"]), "nonfinite well result")
                if engine != "flow":
                    require(abs(delta) < 1e-7, f"completion sum for {name}")
                well[engine+"_"+c] = q
                well[engine+"_"+c+"_split_error"] = delta
                key = engine+"_allocation_"+c
                step[key] = max(step[key], abs(delta))
        tables["wells"].append(well)

        def track(key, xs):
            for label, a, b in PAIRS:
                col = label+"_"+key
                step[col] = max(step[col], abs(xs[a]-xs[b]))

        track("bhp", [w["bhp"] for w in ws])
        for i, c in enumerate(COMP):
            track("well_"+c, [w["rate"][i] for w in ws])
        for perfs in zip(*(w["completions"] for w in ws), strict=True):
            block = perfs[0]["block"]
            record = dict(day=day, well=name, block=block)
            for engine, s, w, p in zip(ENGINES, rows, ws, perfs):
                _, pressure, sw, sg, _, _ = s["blocks"][block-1]
                record.update({engine+"_"+key: val for key, val in zip(
                    ("p", "sw", "sg", "bhp", "head", *COMP),
                    (pressure, sw, sg, w["bhp"], p["head"], *p["rate"]), strict=True)})
                require(math.isfinite(p["head"]), "nonfinite head")
                if engine != "flow":
                    signed = s.get("producer_crossflow") is True and not w["injector"]
                    step[engine+"_reverse_connections"] += int(min(p["rate"]) < -1e-10)
                    require(all((q >= 0 or signed) and abs(v-q*step["dt"]) < 1e-7
                                for v, q in zip(p["volume"], p["rate"], strict=True)), "invalid transfer")
            tables["completions"].append(record)
            step["reverse_connections"] += int(min(perfs[0]["rate"]) < -1e-10)
            track("head", [p["head"] for p in perfs])
            for i, c in enumerate(COMP):
                track("completion_"+c, [p["rate"][i] for p in perfs])
            if name == "INJE1":
                track("injection_completion", [p["rate"][1] for p in perfs])


def write_table(path, rows):
    with path.open("w", newline="") as dst:
        writer = csv.DictWriter(dst, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def compare(folder, output, detail=None, *, cpu_replay=None):
    baseline, matched = folder/"baseline", folder/"matched"
    hardware = json.loads((folder/"hardware.json").read_text())
    require(hardware["inputs"]["dt.txt"] == digest(HERE/"dt.txt"), "unmatched GPU clock")
    require(hardware["outputs"].keys() == {"cpu", "cuda"}, "missing solver output")
    for ref in (baseline, matched):
        meta = json.loads((ref/"meta.json").read_text())
        require(meta["exit"] == 0 and meta["version"] == "flow 2024.10", "unexpected Flow run")
        for name in ("SPE9.DATA", "TOPSVALUES.DATA", "PERMVALUES.DATA"):
            require(meta["inputs"][name] == hardware["inputs"][name], f"input mismatch for {name}")
        for name in ("SPE9.DATA", "SPE9.UNRST", "SPE9.UNSMRY", "SPE9.SMSPEC"):
            require(meta["output"][name] == digest(ref/name), f"altered {ref.name} {name}")
    for name, value in hardware["outputs"].items():
        require(digest(folder/(name+".jsonl")) == value, f"altered {name} trajectory")
    replay = flow.check_summary(baseline, matched)
    require(max(replay.values()) == 0., "Flow replay changed the adaptive result")
    restarts = flow.check_restarts(baseline, matched)
    with (HERE/"before.csv").open() as f:
        previous = {float(r["day"]): float(r["water_stb_day"]) for r in csv.DictReader(f)}
    clocks = [0., *map(float, (HERE/"dt.txt").read_text().split())]
    require(len(clocks) == 94 and sum(clocks) == 900 and len(previous) == 93, "wrong reference size")
    tables = {k: [] for k in ("steps", "balances", "wells", "completions")}
    cpu_path = folder/"cpu.jsonl" if cpu_replay is None else cpu_replay
    trajectories = (flow.checked_steps(matched), read_native(cpu_path, "cpu"),
                    read_native(folder/"cuda.jsonl", "cuda"))
    day = 0.
    maxima = {}
    if detail:
        detail.writerow(["day", "block", *(e+"_"+k for e in ENGINES for k in CELL)])
    for dt, *rows in zip(clocks, *trajectories, strict=True):
        day += dt
        alignment(rows, day, dt)
        require(all(s.get("producer_crossflow", False) is hardware.get("producer_crossflow", False)
                    for s in rows[1:]), "wrong connection policy")
        step = dict(day=day, dt=dt)
        fields(rows, step, detail)
        if not day:
            initial = [s["inventory"] for s in rows]
            zero, prev = step.copy(), rows
        else:
            step["before"] = previous[day]
            for j, (s, engine) in enumerate(zip(rows, ENGINES)):
                step[engine] = s["injection"][1]
                step[engine+"_balance"] = step[engine+"_interval"] = 0.
                if j:
                    step[engine+"_injection_error"] = abs(step[engine]-step["flow"])
                    step[engine+"_newton"] = s["newton"]
                    step[engine+"_linear"] = s["linear"]
                for i, c in enumerate(COMP):
                    result = ledger(s, prev[j], initial[j], i)
                    tables["balances"].append(dict(day=day, dt=dt, engine=engine, component=c, **result))
                    for key, scale in (("balance", "cumulative_scaled"), ("interval", "interval_scaled")):
                        step[engine+"_"+key] = max(step[engine+"_"+key], abs(result[scale]))
            wells(rows, step, tables)
            tables["steps"].append(step)
            prev = rows
        step["pair_relative_volume"] = max(
            abs(a-b)/max(abs(a), 1.) for k in ("inventory", "produced", "injected")
            for a, b in zip(rows[1][k], rows[2][k], strict=True))
        for k, v in step.items():
            if not k.endswith("_block") and k not in ("day", "dt"):
                if k not in maxima or v > maxima[k]["value"]:
                    maxima[k] = dict(day=day, value=v)
                    if k+"_block" in step:
                        maxima[k]["block"] = step[k+"_block"]
    checks = {"pair_"+k: v for k, v in PAIR_LIMIT.items()}
    for e in ("cpu", "cuda"):
        checks[e+"_injection_error"] = LIMITS["injection_stb_day"]
        checks[e+"_injection_completion"] = LIMITS["injection_completion_stb_day"]
        checks[e+"_interval"] = checks[e+"_balance"] = LIMITS["darcy_scaled_closure"]
    failed = {k: maxima[k] for k, lim in checks.items() if not maxima[k]["value"] <= lim}
    summary = dict(passed=not failed, failures=failed, limits=checks, initial=zero,
                   initial_inventory=dict(zip(ENGINES, initial)), maxima=maxima,
                   rows={k: len(v) for k, v in tables.items()}, grid_states=9000*len(clocks),
                   reverse_connections=sum(s["reverse_connections"] for s in tables["steps"]),
                   producer_crossflow=hardware.get("producer_crossflow", False),
                   reversed={e: sum(s[e+"_reverse_connections"] for s in tables["steps"]) for e in ENGINES[1:]},
                   replay=replay, restarts=restarts)
    if cpu_replay is not None:
        summary["trajectory_sources"] = {
            "cpu": "local replay", "cpu_sha256": digest(cpu_replay),
            "cuda": "recorded", "cuda_sha256": hardware["outputs"]["cuda"],
            "flow": "recorded", "restart_sha256": digest(matched/"SPE9.UNRST"),
        }
    output.mkdir(exist_ok=True, parents=True)
    for k, v in tables.items():
        write_table(output/(k+".csv"), v)
    (output/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    return summary


def live_cpu(folder, output, executable, deck, detail=None):
    """Substitute a fresh CPU trajectory while preserving and checking both original runs."""
    archive = json.loads((HERE/"results/hardware.json").read_text())
    if output.resolve() in ((HERE/"results").resolve(), (folder/"results").resolve()):
        raise ValueError("write local replays to a separate output directory")
    require(json.loads((folder/"hardware.json").read_text()) == archive,
            "supply the original signed CPU and CUDA run, including hardware.json")
    require(archive.get("producer_crossflow") is True, "expected signed producer returns")
    require(deck.name == "SPE9.DATA", "expected SPE9.DATA")
    for name in ("SPE9.DATA", "TOPSVALUES.DATA", "PERMVALUES.DATA"):
        require(digest(deck.parent/name) == archive["inputs"][name], f"wrong replay input {name}")
    require(digest(HERE/"dt.txt") == archive["inputs"]["dt.txt"], "unexpected clock")
    with tempfile.TemporaryDirectory() as tmp:
        trajectory = Path(tmp)/"cpu.jsonl"
        with trajectory.open("wb") as dest:
            subprocess.run([str(executable.resolve()), "--backend", "cpu", "--steps",
                            str(HERE/"dt.txt"), str(deck.resolve()), "--producer-crossflow"],
                           stdout=dest, check=True)
        summary = compare(folder, output, detail, cpu_replay=trajectory)
    summary["trajectory_sources"]["cpu_binary_sha256"] = digest(executable)
    (output/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=ROOT/"target/spe9")
    parser.add_argument("--output", type=Path, default=ROOT/"target/spe9/results")
    parser.add_argument("--cells", type=Path, help="optional gzip CSV of all paired cell states")
    parser.add_argument("--live-cpu", type=Path, metavar="SPE9_STEPS",
                        help="rerun this driver against the original signed CUDA and Flow data")
    parser.add_argument("--deck", type=Path, default=ROOT.parent/"darcy/.data/spe9/SPE9.DATA")
    args = parser.parse_args()

    def audit(detail=None):
        if args.live_cpu:
            return live_cpu(args.inputs, args.output, args.live_cpu, args.deck, detail)
        return compare(args.inputs, args.output, detail)

    if args.cells:
        with gzip.open(args.cells, "wt", compresslevel=2, newline="") as f:
            summary = audit(csv.writer(f, lineterminator="\n"))
    else:
        summary = audit()
    print(summary["rows"], summary["failures"])
    if not summary["passed"]:
        raise SystemExit("SPE9 comparison exceeded limits")


if __name__ == "__main__":
    main()
