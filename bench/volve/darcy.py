"""Reproduce a common-depth connected live-oil case using the pinned Darcy CPU solver."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PSI = 0.45359237 * 9.80665 / 0.0254**2
STB = 42 * 231 * 0.0254**3
MSCF = 1000 * 0.3048**3
DAY = 86400
UNITS = {"oil": STB, "water": STB, "gas": MSCF}
LIMITS = dict(pressure_pa=0.1, saturation=1e-8, rs=1e-6, relative_inventory=1e-8,
              relative_balance=1e-8, relative_step_balance=1e-8,
              relative_rate=1e-6, relative_transfer=1e-6)


def steps(case):
    """Duration in seconds and net withdrawals (+ out, − in) per accepted interval."""
    ids = [t["id"] for t in case["tanks"]]
    for period in case["schedule"]:
        dt = period["duration_s"]/period["steps"]
        controls = {}
        for c in period.get("controls", []):
            if c.get("producer") or c["tank"] in controls or c["tank"] not in ids:
                raise ValueError("Require one prescribed component control per active tank")
            controls[c["tank"]] = c
        net = {}
        for name in ids:
            c = controls.get(name, {})
            net[name] = {k: dt*(c.get("withdrawal_sm3_s", {}).get(k, 0.) -
                                c.get("injection_sm3_s", {}).get(k, 0.)) for k in UNITS}
        for _ in range(period["steps"]):
            yield dt, net


def deck(case):
    """FIELD arrays plus direct graph and volume records read by darcy_driver.rs."""
    tanks = case["tanks"]
    ids = {t["id"]: i for i, t in enumerate(tanks, 1)}
    n = len(ids)
    pvt = case["pvt"]
    if (len(tanks) != n or case.get("aquifers") or any(t.get("aquifer") for t in tanks)
            or len({t["depth_m"] for t in tanks}) != 1
            or pvt["oil"]["model"] != "live" or pvt["gas"]["model"] != "dry"):
        raise ValueError("Darcy replay needs equal depths, live oil, dry gas and unmasked faces")
    rocks = [t["rock"] for t in tanks]
    pr, cr = rocks[0]["reference_pressure_pa"], rocks[0]["compressibility_pa_inv"]
    if any((r["reference_pressure_pa"], r["compressibility_pa_inv"]) != (pr, cr) for r in rocks):
        raise ValueError("Require a common ROCK table")
    water = pvt["water"]

    def line(values):
        return " ".join(format(v, ".17g") for v in values)

    # DX fixes the reference pore volume. The driver replaces Cartesian faces
    # with the listed graph before the first step. Dimensions are not survey data.
    widths = [r["pore_volume_m3"] / STB * (9702/1728) / (.2 * 10000 * 200) for r in rocks]
    top = tanks[0]["depth_m"] / .3048 - 100
    text = [
        "-- Reduced Volve FIELD case. Requires bench/volve/darcy_driver.rs for graph and controls.",
        "-- The Cartesian carrier alone does not reproduce this history.",
        "RUNSPEC", f"DIMENS {n} 1 1 /", "FIELD", "OIL", "GAS", "WATER", "DISGAS", "GRID",
        f"DX {line(widths)} /", f"DY {n}*10000 /", f"DZ {n}*200 /", f"TOPS {n}*{top} /",
        f"PORO {n}*0.2 /", *(f"PERM{d} {n}*1 /" for d in "XYZ"), "PROPS",
        f"ROCK {pr/PSI} {cr*PSI} /",
        "DENSITY " + line(case["density_kg_m3"][k]*.3048**3/.45359237 for k in UNITS) + " /",
        "PVTW " + line([water["reference_pressure_pa"]/PSI, water["b"],
                        water["compressibility_pa_inv"]*PSI, water["viscosity_pa_s"]*1000,
                        water["viscosibility_pa_inv"]*PSI]) + " /", "PVTO"]
    for branch in pvt["oil"]["branches"]:
        text.append(str(branch["rs"]*STB/MSCF))
        for p in branch["points"]:
            text.append(line([p["pressure_pa"]/PSI, p["b"], p["viscosity_pa_s"]*1000]))
        text[-1] += " /"
    text.extend(["/", "PVDG"])
    for p in pvt["gas"]["points"]:
        text.append(line([p["pressure_pa"]/PSI, p["b"]*MSCF/STB, p["viscosity_pa_s"]*1000]))
    for name, table in (("SWOF", "water_oil"), ("SGOF", "gas_oil")):
        text.extend(["/", name])
        for r in case["relperm"][table]:
            text.append(line([r["s"], r["kr"], r["kro"], 0]))
    text.extend(["/", "SOLUTION"])
    for key, field, unit in (("PRESSURE", "pressure_pa", PSI), ("SWAT", "sw", 1.),
                             ("SGAS", "sg", 1.), ("RS", "rs", MSCF/STB)):
        text.append(key + " " + line(t["initial"][field]/unit for t in tanks) + " /")
    text.extend(["SUMMARY", "BPR", *(f"{i} 1 1 /" for i in ids.values()), "/", "SCHEDULE", "TUNING", "/ / 15 8 100 /",
                 "-- Graph records specify one-based i j and rb cP/(psi day).",
                 "-- Transfer records give net withdrawn STB oil, STB water, Mscf gas per block."])
    for edge in case["connections"]:
        trans = edge["transmissibility_m3"]*PSI*1000*DAY/STB
        text.append(f'-- VOLVE_FACE {ids[edge["from"]]} {ids[edge["to"]]} {trans}')
    for dt, net in steps(case):
        text.append("-- VOLVE_NET " + line(net[name][k]/u for name in ids for k, u in UNITS.items()))
        text.append(f"TSTEP {dt/DAY} /")
    return "\n".join([*text, "END", ""])


def run(path):
    """Compile in temporary storage and run from the exported FIELD file alone."""
    subprocess.run([sys.executable, ROOT / "native/verify_pin.py"], check=True, stdout=subprocess.PIPE)
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / ("driver.exe" if sys.platform == "win32" else "driver")
        subprocess.run(["rustc", "--edition=2021", "-O", HERE / "darcy_driver.rs",
                        "-o", binary], check=True)
        result = subprocess.run([binary, path], capture_output=True, text=True)
        if result.returncode:
            raise ValueError(result.stderr.strip())
    return result.stdout


def audit(case, report, text, dates=None):
    """Audit the exact accepted calendar, cell and field ledgers and every face."""
    lines = iter(text.splitlines())

    def read(tag, count):
        parts = next(lines, "").split()
        if len(parts) != count+1 or parts[0] != tag:
            raise ValueError(f"Missing or malformed Darcy {tag} row")
        values = list(map(float, parts[1:]))
        if not all(map(math.isfinite, values)):
            raise ValueError(f"Nonfinite Darcy {tag} value")
        return values

    names = [t["id"] for t in case["tanks"]]
    edges = [(e["from"], e["to"]) for e in case["connections"]]
    controls = [(0., {name: dict.fromkeys(UNITS, 0.) for name in names}), *steps(case)]
    if len(report["states"]) != len(controls) or dates is not None and len(dates) != len(controls):
        raise ValueError("Unmatched number of report dates")
    # Cumulative gross incoming amounts scale local component checks. In a
    # cell that starts water-filled the first hydrocarbons may be very small.
    paths = {e: dict.fromkeys(UNITS, 0.) for e in edges}
    gross = {e: dict.fromkeys(UNITS, 0.) for e in edges}
    initial, net_out, incoming, previous = {}, {}, {}, {}
    tables = {"cells": [], "faces": [], "field": []}
    worst = {}
    restarts = []
    elapsed = 0.

    def check(metric, signed, location):
        if not math.isfinite(signed):
            raise ValueError(f"Nonfinite {metric} at {location}")
        if metric not in worst or abs(signed) > abs(worst[metric]["signed"]):
            worst[metric] = dict(stamp, signed=signed, location=location)

    for index, (state, (dt, external)) in enumerate(zip(report["states"], controls)):
        elapsed += dt
        step, days, iterations, restart = read("STEP", 4)
        if step != index or any(abs(time-elapsed) > 1e-5 for time in (days*DAY, state["time_s"])):
            raise ValueError(f"Unaligned Darcy/Rumbal step {index}")
        stamp = dict(step=index, date=dates[index] if dates else "", day=days)
        if restart:
            restarts.append(stamp)
        if ([t["id"] for t in state["tanks"]] != names or
                [(e["from"], e["to"]) for e in state["connections"]] != edges):
            raise ValueError("Cell or face order changed")
        cells = {name: read("CELL", 7) for name in names}
        out = {name: v.copy() for name, v in external.items()}
        received = {name: {k: max(-v, 0.) for k, v in x.items()} for name, x in external.items()}
        if index:
            for e, r in zip(edges, state["connections"]):
                a, b = e
                row = dict(stamp, source=a, target=b)
                for q, (k, u) in zip(read("FACE", 3), UNITS.items()):
                    rate, other = q*u/DAY, r["rate_sm3_s"][k]
                    amount = rate*dt
                    out[a][k] += amount
                    out[b][k] -= amount
                    received[b if amount >= 0 else a][k] += abs(amount)
                    paths[e][k] += amount
                    gross[e][k] += abs(amount)
                    transfer = r["transfer_sm3"][k]
                    here = f"{a}->{b} {k}"
                    check("relative_rate", (other-rate)/max(abs(rate), u/dt), here)
                    check("relative_transfer", (transfer-paths[e][k])/max(gross[e][k], u), here)
                    row[f"darcy_{k}_sm3_day"], row[f"rumbal_{k}_sm3_day"] = rate*DAY, other*DAY
                    row[f"darcy_{k}_sm3"], row[f"rumbal_{k}_sm3"] = paths[e][k], transfer
                tables["faces"].append(row)
        inventory = {name: {k: x*u for x, (k, u) in zip(v[4:], UNITS.items())}
                     for name, v in cells.items()}
        for name, r in zip([*names, None], [*state["tanks"], state]):
            row = dict(stamp)
            if name is not None:
                p, sw, sg, rs = cells[name][:4]
                row["tank"] = name
                for key, value in (("pressure_pa", p*PSI), ("sw", sw), ("sg", sg), ("so", 1-sw-sg),
                                   ("rs", rs*MSCF/STB)):
                    # Rs has no physical meaning in the absence of oil.
                    if key == "rs" and sw+sg == 1.:
                        row["darcy_rs"] = row["rumbal_rs"] = None
                        continue
                    row["darcy_"+key], row["rumbal_"+key] = value, r[key]
                    check("saturation" if key in ("so", "sw", "sg") else key,
                          r[key]-value, f"{name} {key}")
            else:
                row["darcy_newton"] = int(iterations)
                row["coordinate_restart"] = bool(restart)
                row["rumbal_newton"] = state["newton_iterations"]
            for k, u in UNITS.items():
                here = f"{name or 'field'} {k}"
                key = (name, k)
                if name is None:
                    amount = math.fsum(x[k] for x in inventory.values())
                    transfer = math.fsum(x[k] for x in external.values())
                    inflow = math.fsum(max(-x[k], 0.) for x in external.values())
                else:
                    amount, transfer, inflow = inventory[name][k], out[name][k], received[name][k]
                if not index:
                    initial[key], net_out[key], incoming[key], previous[key] = amount, 0., 0., 0.
                net_out[key] += transfer
                incoming[key] += inflow
                scale = max(initial[key]+incoming[key], u)
                residual = amount-initial[key]+net_out[key]
                check("relative_inventory", (r["inventory_sm3"][k]-amount)/scale, here)
                row[f"darcy_{k}_sm3"], row[f"rumbal_{k}_sm3"] = amount, r["inventory_sm3"][k]
                for term, error, source in (("balance", residual, "balance_error_sm3"),
                                            ("step_balance", residual-previous[key], "step_error_sm3")):
                    for solver, value in (("darcy", error), ("rumbal", r[source][k])):
                        check("relative_"+term, value/scale, f"{solver} {here}")
                        row[f"{solver}_{k}_{term}_sm3"] = value
                previous[key] = residual
            tables["field" if name is None else "cells"].append(row)
    accepted, cnv, balance = read("END", 3)
    if accepted != len(controls)-1 or next(lines, None) is not None:
        raise ValueError("Unmatched Darcy steps")
    maxima = {k: abs(loc["signed"]) for k, loc in worst.items()}
    failures = [k for k, v in maxima.items() if v > LIMITS[k]]
    result = dict(backend="cpu", commit=json.loads((ROOT/"native/darcy-pin.json").read_text())["commit"],
                  steps=int(accepted), coordinate_restarts=restarts, cells=len(names), faces=len(edges), max_cnv=cnv, max_balance=balance,
                  maxima=maxima, worst=worst, limits=LIMITS, failures=failures, passed=not failures)
    return result, tables


def compare(case, report, output, dates=None):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    path = output / "Volve.DATA"
    path.write_text(deck(case), encoding="utf-8")
    result, tables = audit(case, report, run(path), dates)
    for key, rows in tables.items():
        with (output / f"darcy-{key}.csv").open("w", newline="", encoding="utf-8") as f:
            if rows:
                writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
    (output / "darcy-summary.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    return result
