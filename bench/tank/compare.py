#!/usr/bin/env python3
"""Run the single-cell pairs independently and compare every accepted time level.

Darcy prints a final component residual only. Repeat shorter schedules from
the same initial state and check that their CSVs match the full trajectory.
No Darcy output is used to generate any input to Rumbal, or vice versa.
"""
import argparse
import csv
import io
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
PSI = 0.45359237 * 9.80665 / 0.0254**2
STB = 42 * 231 * 0.0254**3
MSCF = 1000 * 0.3048**3
DAY = 86400
# In the same order as the three component diagnostics in darcy::Stats.
COMPONENTS = (("oil", STB, "FOPT", None), ("water", STB, "FWPT", "FWIT"),
              ("gas", MSCF, "FGPT", "FGIT"))
DARCY_OPTIONS = ["--blocks", "1", "--cnv", "1e-11", "--balance", "1e-11",
                 "--linear-tol", "1e-10"]
LIMITS = {
    "pressure_pa": 0.1,
    "bhp_pa": 0.1,
    "saturation": 1e-8,
    "rs": 1e-6,
    "rv": 1e-10,
    "relative_inventory": 1e-8,
    "relative_produced": 1e-8,
    "relative_injected": 1e-8,
    "rumbal_relative_balance": 1e-8,
    "darcy_relative_balance": 1e-8,
    "rumbal_relative_step_balance": 1e-8,
    "darcy_relative_step_balance": 1e-8,
    "darcy_reconstruction": 1e-8,
}


def checked(value):
    if not math.isfinite(value):
        raise ValueError(f"nonfinite value {value}")
    return value


def run(args):
    result = subprocess.run(args, capture_output=True, text=True, timeout=60)
    if result.returncode:
        raise ValueError(f"{args[0]} failed: {result.stderr.strip()}")
    return result


def darcy_options(cells):
    return ["--blocks", ",".join(str(i + 1) for i in range(cells)), *DARCY_OPTIONS[2:]]


def darcy_run(binary, path, count, cells=1):
    result = run([binary, path, *darcy_options(cells)])
    stats = json.loads(result.stderr)
    rows = list(csv.DictReader(io.StringIO(result.stdout)))
    if (stats["active_cells"], stats["accepted_steps"], stats["rejected_steps"],
            stats["report_steps"], len(rows)) != (cells, count, 0, count, count):
        raise ValueError(f"expected {cells} active cells, {count} reports and exactly one "
                         f"accepted step per report without retries, got {stats}")
    errors = stats["inventory_error"]
    if len(errors) != 3:
        raise ValueError("Darcy must report exactly three component errors")
    return rows, [checked(x) for x in errors]


def darcy_history(binary, path, cells=1):
    deck = path.read_text()
    ends = [m.end() for m in re.finditer(r"^\s*TSTEP\s+[^/\n]+/", deck, re.MULTILINE)]
    if not ends:
        raise ValueError("expected one TSTEP record per step")
    rows, final_error = darcy_run(binary, path, len(ends), cells)
    errors = []
    with tempfile.TemporaryDirectory() as tmp:
        prefix = Path(tmp) / "prefix.DATA"
        for count, end in enumerate(ends[:-1], 1):
            prefix.write_text(deck[:end] + "\nEND\n")
            replay, error = darcy_run(binary, prefix, count, cells)
            if replay != rows[:count]:
                raise ValueError(f"Darcy schedule prefix diverged at length {count}")
            errors.append(error)
    return rows, errors + [final_error]


def interpolate(points, key, x, ordinate):
    lo, hi = points[0], points[1]
    for lo, hi in zip(points, points[1:]):
        if x <= hi[key]:
            break
    fraction = (x - lo[key]) / (hi[key] - lo[key])
    return (1 - fraction) * ordinate(lo) + fraction * ordinate(hi)


def volume(table, p):
    """Quadratic multiplier common to compressible rock and inverse water B."""
    x = table["compressibility_pa_inv"] * (p - table["reference_pressure_pa"])
    return 1 + x + x**2 / 2


def coefficients(pvt, state, mobility=False):
    """Interpolate 1/B for storage or 1/(B mu) for transport from SI tables."""
    p = state["pressure_pa"]
    rs, rv = state["rs"], state["rv"]
    oil, water, gas = pvt["oil"], pvt["water"], pvt["gas"]

    def inverse(point):
        return 1 / (point["b"] * point["viscosity_pa_s"]) if mobility else 1 / point["b"]

    def inv_b_at(table, pressure):
        return interpolate(table["points"], "pressure_pa", pressure, inverse)

    if oil["model"] == "dead":
        bo = inv_b_at(oil, p)
    else:
        def bubble(branch):
            return branch["points"][0]["pressure_pa"]
        dp = p - interpolate(oil["branches"], "rs", rs, bubble)
        bo = interpolate(oil["branches"], "rs", rs,
                         lambda branch: inv_b_at(branch, bubble(branch) + dp))

    if gas["model"] == "dry":
        bg = inv_b_at(gas, p)
    else:
        def saturated(branch):
            return branch["points"][0]["rv"]
        fraction = rv / interpolate(gas["branches"], "pressure_pa", p, saturated)
        bg = interpolate(gas["branches"], "pressure_pa", p, lambda branch:
                         interpolate(branch["points"][::-1], "rv", fraction * saturated(branch), inverse))

    if mobility:
        water = dict(water, compressibility_pa_inv=water["compressibility_pa_inv"]
                     - water["viscosibility_pa_inv"])
        bw = volume(water, p) * inverse(water)
    else:
        bw = volume(water, p) / water["b"]
    return bo, bw, bg


def storage(case, state):
    """Third calculation from SI tables and observed state, independent of both solvers."""
    rock = case["rock"]
    pv = rock["pore_volume_m3"] * volume(rock, state["pressure_pa"])
    rs, rv = state["rs"], state["rv"]
    bo, bw, bg = coefficients(case["pvt"], state)
    sw, sg = state["sw"], state["sg"]
    x, y = pv * (1 - (sw + sg)) * bo, pv * sg * bg
    return {"oil": x + rv*y, "water": pv * sw * bw, "gas": y + rs*x}


def darcy_state(row, block=1):
    def number(field):
        return checked(float(row[field]))
    return {
        "time_s": number("day") * DAY,
        "pressure_pa": number(f"BPR_{block}") * PSI,
        "bhp_pa": number("WBHP_P1") * PSI if "WBHP_P1" in row else None,
        "so": number(f"BOSAT_{block}"), "sw": number(f"BWSAT_{block}"), "sg": number(f"BGSAT_{block}"),
        "rs": number(f"BRS_{block}") * MSCF / STB, "rv": number(f"BRV_{block}") * STB / MSCF,
        "produced_sm3": {c: number(prod) * unit for c, unit, prod, _ in COMPONENTS},
        "injected_sm3": {c: number(inj) * unit if inj else 0.0 for c, unit, _, inj in COMPONENTS},
    }


def compare(name, case, states, rows, errors):
    """Check alignment before computing errors. Return all pairs even on a tolerance failure."""
    expected = sum(period["steps"] for period in case["schedule"])
    if not expected or (len(states) - 1, len(rows), len(errors)) != (expected,) * 3:
        raise ValueError(f"{name}: unmatched or missing time levels")
    initial = storage(case, case["initial"])
    if states[0]["time_s"] != 0:
        raise ValueError(f"{name}: expected Rumbal initial state")
    for c, unit, _, _ in COMPONENTS:
        actual = states[0]["inventory_sm3"][c]
        if not math.isclose(actual, initial[c], rel_tol=1e-11, abs_tol=unit * 1e-10):
            raise ValueError(f"{name}: incorrect initial {c} inventory")

    pairs = []
    maxima = dict.fromkeys(LIMITS, 0.0)
    previous = {c: (0.0, 0.0) for c, *_ in COMPONENTS}
    timesteps = (s["duration_s"] / s["steps"] for s in case["schedule"] for _ in range(s["steps"]))
    t = 0.0
    for i, (dt, r, d, native) in enumerate(zip(timesteps, states[1:], rows, errors, strict=True), 1):
        t += dt
        if not all(math.isclose(t, v, rel_tol=1e-13, abs_tol=1e-6)
                   for v in (r["time_s"], d["time_s"])):
            raise ValueError(f"{name}: time mismatch at step {i}")
        observed = storage(case, d)
        pair = {"case": name, "step": i, "time_s": t, "phase": r["phase"]}
        failed = set()

        def check(metric, value):
            error = abs(checked(value))
            maxima[metric] = max(maxima[metric], error)
            if error > LIMITS[metric]:
                failed.add(metric)

        def record(key, left, right):
            pair[f"rumbal_{key}"] = checked(left)
            pair[f"darcy_{key}"] = checked(right)
            return left - right

        for field in ("pressure_pa", "so", "sw", "sg", "rs", "rv"):
            diff = record(field, r[field], d[field])
            check("saturation" if field in ("so", "sw", "sg") else field, diff)
        if d["bhp_pa"] is not None:
            check("bhp_pa", record("bhp_pa", r["bhp_pa"], d["bhp_pa"]))
        else:
            if r.get("bhp_pa") is not None:
                raise ValueError(f"{name}: no Darcy producer for reported Rumbal BHP")
            pair["rumbal_bhp_pa"] = pair["darcy_bhp_pa"] = None

        for (c, unit, _, _), darcy_error in zip(COMPONENTS, native, strict=True):
            # Darcy normalizes by the largest of initial + injected, production
            # and one FIELD unit. Undo that normalization after conversion to SI.
            available = initial[c] + d["injected_sm3"][c]
            produced = d["produced_sm3"][c]
            scale = max(available, produced, unit)
            residual = darcy_error * scale
            inventory = available - produced + residual
            check("darcy_reconstruction", (observed[c] - inventory) / scale)
            check("relative_inventory",
                  record(f"{c}_inventory_sm3", r["inventory_sm3"][c], inventory) / scale)
            for key in ("produced", "injected"):
                field = f"{key}_sm3"
                delta = record(f"{c}_{field}", r[field][c], d[field][c])
                check(f"relative_{key}", delta / scale)

            # Audit Rumbal's published closure against its own returned inventory.
            closure = r["balance_error_sm3"][c]
            actual = (r["inventory_sm3"][c] - initial[c]
                      + r["produced_sm3"][c] - r["injected_sm3"][c])
            if abs(closure - actual) > 1e-11 * scale:
                raise ValueError(f"{name}: inconsistent {c} ledger at step {i}")
            record(f"{c}_balance_sm3", closure, residual)
            record(f"{c}_relative_balance", closure / scale, darcy_error)
            check("darcy_relative_balance", darcy_error)
            check("rumbal_relative_balance", closure / scale)

            # Difference physical volumes, never the normalized diagnostics
            # whose denominator can change when the component is injected.
            last_r, last_d = previous[c]
            step_error = r["step_error_sm3"][c]
            if abs(step_error - (closure - last_r)) > 1e-11 * scale:
                raise ValueError(f"{name}: inconsistent interval {c} ledger at step {i}")
            record(f"{c}_step_balance_sm3", step_error, residual - last_d)
            check("rumbal_relative_step_balance", step_error / scale)
            check("darcy_relative_step_balance", (residual - last_d) / scale)
            previous[c] = (closure, residual)

        pair["failures"] = " ".join(sorted(failed))
        pairs.append(pair)
    return pairs, {"steps": len(pairs), "failed_steps": sum(bool(p["failures"]) for p in pairs),
                   "max_abs": maxima}


def run_case(rumbal, path):
    case = json.loads(path.read_text())
    report = json.loads(run([rumbal, "run", path]).stdout)
    if report["schema_version"] != 1 or report["kind"] != "black_oil":
        raise ValueError(f"{path.stem}: unexpected Rumbal schema")
    return case, report["states"]


def suite(rumbal, darcy, directory=HERE / "cases"):
    models = {p.stem for p in directory.glob("*.json")}
    decks = {p.stem for p in directory.glob("*.DATA")}
    if not models or models != decks:
        raise ValueError(f"empty or unmatched fixtures: {sorted(models ^ decks)}")
    pairs, cases = [], {}
    for name in sorted(models):
        case, states = run_case(rumbal, directory / f"{name}.json")
        rows, errors = darcy_history(darcy, directory / f"{name}.DATA")
        compared, cases[name] = compare(name, case, states, [darcy_state(row) for row in rows], errors)
        pairs.extend(compared)
    summary = {
        "steps": len(pairs), "failed_steps": sum(c["failed_steps"] for c in cases.values()),
        "limits": LIMITS, "darcy_options": DARCY_OPTIONS,
        "max_abs": {k: max(c["max_abs"][k] for c in cases.values()) for k in LIMITS},
        "cases": cases,
    }
    return pairs, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rumbal", default=os.environ.get("RUMBAL_BIN", "rumbal"))
    parser.add_argument("--darcy", default=os.environ.get("DARCY_BIN", "darcy"))
    parser.add_argument("--output", type=Path, default=HERE.parents[1] / "target" / "tank-results")
    args = parser.parse_args()
    try:
        pairs, summary = suite(args.rumbal, args.darcy)
        args.output.mkdir(parents=True, exist_ok=True)
        with (args.output / "timesteps.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=pairs[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(pairs)
        (args.output / "summary.json").write_text(json.dumps(summary, allow_nan=False, indent=2) + "\n")
    except (ValueError, OSError, KeyError, TypeError, subprocess.SubprocessError) as exc:
        parser.exit(2, f"comparison failed: {exc}\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "cases"}, allow_nan=False, indent=2))
    if summary["failed_steps"]:
        parser.exit(1, f"tolerances exceeded, see {args.output / 'timesteps.csv'}\n")


if __name__ == "__main__":
    main()
