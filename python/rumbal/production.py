"""Couple the Darcy CPU CLI bidirectionally to Rumbal's gathering solver.

A trial reruns the accepted schedule from time zero and appends a single
candidate vector of BHPs. Only a converged trial enters the next prefix.
See docs/darcy-production.md for the supported FIELD deck subset.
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

from rumbal import RumbalError, run, validate
from rumbal.darcy import DAY_S, PSI_PA, STB_M3

MSCF_M3 = 1000 * 0.3048**3
WI_M3 = STB_M3 * 0.001 / (DAY_S * PSI_PA)
UNITS = {"oil": STB_M3, "water": STB_M3, "gas": MSCF_M3}
TOL_PA = 0.001
ALLOCATION_TOL = 2e-7
DARCY_TOL = 1e-11


def _number(value):
    x = float(value)
    if not math.isfinite(x):
        raise ValueError("nonfinite coupling quantity")
    return x


def _template(source, reservoir, wells):
    """Check the datum, explicit WI and global cell of every producer."""
    lines = re.sub(r"--[^\n]*", "", source)
    parts = re.split(r"\bSCHEDULE\b", lines)
    if len(parts) != 2 or not re.search(r"\bFIELD\b", parts[0]):
        raise ValueError("expected a FIELD template ending after COMPDAT")
    header, schedule = parts
    if (re.search(r"\b(INCLUDE|WPIMULT|ACTNUM|DRSDT|COPY|EQUALS|MULTIPLY|ADD|SWATINIT)\b", lines, re.I)
            or re.search(r"\b(WCONINJE|WCONPROD|TSTEP|DATES|WELSPECS|COMPDAT)\b", header, re.I)):
        raise ValueError("unsupported keyword in the Darcy production template")

    def array(keyword, count):
        records = re.findall(rf"\b{keyword}\s+([^/]+)/", header)
        if len(records) != 1:
            raise ValueError(f"expected one {keyword} array")
        out = []
        for word in records[0].split():
            n, _, raw = word.rpartition("*")
            size = int(n or 1)
            if not 0 < size <= count - len(out):
                raise ValueError(f"invalid {keyword} repeat count")
            out.extend([_number(raw)] * size)
        if len(out) != count:
            raise ValueError(f"expected {count} explicit {keyword} values")
        return out

    tanks = reservoir["tanks"]
    dims = array("DIMENS", 3)
    if not all(n > 0 and n.is_integer() for n in dims) or math.prod(dims) != len(tanks):
        raise ValueError("expected one Darcy block per tank")
    nx, ny, nz = map(int, dims)
    tops, dz = array("TOPS", len(tanks)), array("DZ", len(tanks))
    # Restrict the schedule tail to the two tables. No prior controls,
    # includes, wildcard names or extra completions can enter a replay.
    tail = re.fullmatch(r"\s*WELSPECS\s+(.+?/)\s*/\s*COMPDAT\s+(.+?/)\s*/\s*", schedule, re.S)
    if not tail:
        raise ValueError("expected only WELSPECS and COMPDAT in the template schedule")

    def table(text, size):
        rows = {}
        for record in text.split("/"):
            fields = record.split()
            if fields:
                if len(fields) != size or fields[0] in rows:
                    raise ValueError("expected one explicit completion per producer")
                rows[fields[0]] = fields
        if not wells or set(wells) != set(rows):
            raise ValueError("Darcy and production well IDs differ")
        return rows

    specs, completions = table(tail[1], 6), table(tail[2], 9)
    for name, w in wells.items():
        if not re.fullmatch(r"[A-Z][A-Z0-9_]*", name):
            raise ValueError("use uppercase alphanumeric well IDs or underscores")
        spec = specs[name]
        _, xi, yj, zk, end, active, flag, wi, _ = completions[name]
        i, j, k = int(xi), int(yj), int(zk)
        if (not (1 <= i <= nx and 1 <= j <= ny and 1 <= k <= nz) or k != int(end)
                or active != "OPEN" or flag != "*" or spec[5] not in {"OIL", "GAS"}):
            raise ValueError(f"expected one open producer completion for {name}")
        block = (i - 1) + nx * ((j - 1) + ny * (k - 1))
        tank = tanks[block]
        if tank["id"] != w["tank"]:
            raise ValueError(f"{name} completion and tank refer to different blocks")
        depth = (tops[block] + dz[block] / 2) * 0.3048
        if max(abs(_number(spec[4]) * 0.3048 - depth), abs(tank["depth_m"] - depth)) > 1e-6:
            raise ValueError(f"{name} BHP datum must coincide with the completion and tank depth")
        if not math.isclose(_number(wi) * WI_M3, w["connection_m3"], rel_tol=1e-10):
            raise ValueError(f"{name} completion factor differs from the production model")
    return source.rstrip() + "\n"


def _step(bhp, dt):
    lines = ["WCONPROD"]
    for name, p in bhp.items():
        lines.append(f"  {name} OPEN BHP 5* {p / PSI_PA:.17g} /")
    lines += ["/", f"TSTEP {dt / DAY_S:.17g} /"]
    return "\n".join(lines) + "\n"


def _read(stdout, diagnostics, accepted, tank_ids, bhp, dt, previous):
    """Read native end rates and interval transfers, retaining the original row."""
    reader = csv.DictReader(io.StringIO(stdout))
    rows = list(reader)
    count = len(accepted) + 1
    stats = json.loads(diagnostics)
    if (stats["active_cells"], stats["accepted_steps"], stats["report_steps"],
            stats["rejected_steps"], len(rows)) != (len(tank_ids), count, count, 0, count):
        raise ValueError("expected one accepted Darcy step per report, no retries and all blocks")
    if any(not 0 <= _number(stats[k]) <= DARCY_TOL for k in ("max_cnv", "max_balance")):
        raise ValueError("Darcy did not meet the specified nonlinear tolerances")
    if rows[:-1] != accepted:
        raise ValueError("Darcy replay diverged from its accepted prefix")
    row = rows[-1]
    if len(row) != len(reader.fieldnames) or None in row or None in row.values():
        raise ValueError("malformed Darcy CSV report")
    if {k[5:] for k in row if k.startswith("WBHP_")} != set(bhp):
        raise ValueError("unexpected Darcy well columns")

    def value(key):
        return _number(row[key])

    elapsed = (previous["time_s"] if previous else 0.0) + dt
    if not math.isclose(elapsed, value("day") * DAY_S, rel_tol=1e-12, abs_tol=1e-6):
        raise ValueError("Darcy timestep and network schedule disagree")
    if value("FPR") <= 0:
        raise ValueError("invalid Darcy field pressure")
    if any(abs(value("WBHP_" + w) * PSI_PA - b) > 1e-5 for w, b in bhp.items()):
        raise ValueError("Darcy did not apply the candidate BHP")
    if any(value(key) != 0 for key in ("FWIR", "FGIR", "FWIT", "FGIT")):
        raise ValueError("unexpected injection in the Darcy production case")
    inventory = dict(zip(UNITS, map(_number, stats["inventory_error"]), strict=True))
    if any(abs(e) > 1e-8 for e in inventory.values()):
        raise ValueError("Darcy inventory balance exceeds tolerance")
    rates, volumes = {}, {}
    for c, unit in UNITS.items():
        code = "F" + c[0].upper() + "P"
        q = rates[c] = value(code + "R") * unit / DAY_S
        cumulative = volumes[c] = value(code + "T") * unit
        prior = previous["produced_sm3"][c] if previous else 0.0
        # FIELD values are rounded to ten decimal places on output.
        tol = 2e-10 * unit * (1 + dt / DAY_S) + 1e-13 * abs(cumulative)
        if q < 0 or cumulative < prior or abs(cumulative - prior - dt * q) > tol:
            raise ValueError(f"Darcy {c} end rate disagrees with the integrated transfer")
    tanks = []
    for n, key in enumerate(tank_ids, 1):
        p = value(f"BPR_{n}") * PSI_PA
        so, sw, sg = [value(f"B{phase}SAT_{n}") for phase in "OWG"]
        rs = value(f"BRS_{n}") * MSCF_M3 / STB_M3
        rv = value(f"BRV_{n}") * STB_M3 / MSCF_M3
        if (p <= 0 or min(so, sw, sg, rs, rv) < 0 or max(so, sw, sg) > 1
                or abs(so + sw + sg - 1) > 2e-10):
            raise ValueError(f"invalid Darcy block state at {key}")
        tanks.append(dict(id=key, pressure_pa=p, so=so, sw=sw, sg=sg, rs=rs, rv=rv))
    return row, dict(time_s=elapsed, dt_s=dt, tanks=tanks, bhp_pa=bhp, inventory_error=inventory,
                     production_sm3_s=rates, produced_sm3=volumes, injected_sm3=dict.fromkeys(UNITS, 0.0))


def _allocation(state, wells, fluid, relperm, binary):
    """A sole producer owns the field rate. Multiple producers require cell data."""
    for cell in state["tanks"]:
        if not fluid["min_pressure_pa"] <= cell["pressure_pa"] <= fluid["max_pressure_pa"]:
            raise ValueError(f"Darcy pressure at {cell['id']} is outside the fluid pressure interval")
    field = state["production_sm3_s"]
    if len(wells) == 1:
        result = {next(iter(wells)): field}
    else:
        cells = {b["id"]: b for b in state["tanks"]}
        completions = []
        for name, well in wells.items():
            cell = cells[well["tank"]]
            completions.append(dict(id=name, bhp_pa=state["bhp_pa"][name],
                                    connection_m3=well["connection_m3"],
                                    **{k: cell[k] for k in ("pressure_pa", "sw", "sg", "rs", "rv")}))
        model = dict(kind="completion_rates", schema_version=1, fluid=fluid,
                     relperm=relperm, completions=completions)
        result = run(model, binary=binary)["rates_sm3_s"]
    if set(result) != set(wells):
        raise ValueError("completion rate allocation did not return every well")
    error = {}
    for c, unit in UNITS.items():
        rates = [_number(q[c]) for q in result.values()]
        error[c] = math.fsum(rates) - field[c]
        if min(rates) < 0 or abs(error[c]) > ALLOCATION_TOL * max(unit / DAY_S, field[c]):
            raise ValueError(f"{c} well allocation differs from the Darcy field rate")
    state.update(rates_sm3_s=result, allocation_error_sm3_s=error)


def _exports(state, previous):
    """Independently check feed and three outlet streams against actual transfers."""
    ports = state["gathering"]["separator"]
    exported, errors = {}, {}
    for c, unit in UNITS.items():
        feed = _number(ports["feed_sm3_s"][c])
        allocated = math.fsum(q[c] for q in state["rates_sm3_s"].values())
        outgoing = [_number(ports[p + "_sm3_s"][c]) for p in UNITS]
        q = math.fsum(outgoing)
        if (feed < 0 or min(outgoing) < 0 or max(abs(q - feed), abs(feed - allocated))
                > 1e-11 * max(allocated, unit / DAY_S)):
            raise ValueError(f"separator {c} component is not conserved")
        prior = previous["exported_sm3"][c] if previous else 0.0
        exported[c] = prior + q * state["dt_s"]
        total = state["produced_sm3"][c]
        errors[c] = exported[c] - total
        if abs(errors[c]) > ALLOCATION_TOL * max(total, unit * state["time_s"] / DAY_S):
            raise ValueError(f"separator {c} export differs from cumulative production")
    state.update(exported_sm3=exported, transfer_error_sm3=errors)


def _direction(matrix, residual):
    """Partial pivoting on the small, generally nonsymmetric pressure Jacobian."""
    n = len(residual)
    a = [row + [-r] for row, r in zip(matrix, residual, strict=True)]
    for k in range(n):
        pivot = max(range(k, n), key=lambda i: abs(a[i][k]))
        a[k], a[pivot] = a[pivot], a[k]
        if abs(a[k][k]) < 1e-12:
            raise ValueError("singular coupled BHP Jacobian")
        for i in range(k + 1, n):
            factor = a[i][k] / a[k][k]
            for j in range(k + 1, n + 1):
                a[i][j] -= factor * a[k][j]
    x = [0.0] * n
    for i in reversed(range(n)):
        dot = math.fsum(a[i][j] * x[j] for j in range(i + 1, n))
        x[i] = _number((a[i][n] - dot) / a[i][i])
    return x


def _couple(evaluate, start, lower, upper):
    """Finite difference full interference between producers. No trial mutates history."""
    names = list(start)
    pressure = list(start.values())
    calls = 0

    def trial(x):
        nonlocal calls
        calls += 1
        observation = evaluate(dict(zip(names, x, strict=True)))
        residual = [_number(observation["pressure_residual_pa"][w]) for w in names]
        return observation, residual, max(map(abs, residual))

    reopened = set()
    result, residual, norm = trial(pressure)
    for iteration in range(21):
        if norm <= TOL_PA:
            result.update(trials=calls, newton_iterations=iteration)
            return result
        if iteration == 20:
            break
        n = len(names)
        jacobian = [[0.0] * n for _ in names]
        for j, p in enumerate(pressure):
            h = max(10.0, 1e-5 * p)
            if p + h > upper:
                h = -h
            test = pressure.copy()
            test[j] = min(upper, max(lower, p + h))
            if test[j] == p:
                raise ValueError("no admissible BHP perturbation")
            _, plus, _ = trial(test)
            for i in range(n):
                jacobian[i][j] = (plus[i] - residual[i]) / (test[j] - p)
        update = _direction(jacobian, residual)
        fraction = 1.0
        while fraction >= 2**-16:
            test = [min(upper, max(lower, p + fraction * d)) for p, d in zip(pressure, update)]
            try:
                candidate = trial(test)
            except RumbalError:
                # A long Newton update may leave the pressure domain of the traverse.
                fraction *= 0.5
                continue
            # Static head and flowing head can be discontinuous at startup.
            # Permit one switch per producer without residual decrease.
            opening = {w for w, q in result.get("rates_sm3_s", {}).items()
                       if w not in reopened and not any(q.values())
                       and any(candidate[0]["rates_sm3_s"][w].values())}
            if opening or candidate[2] < norm:
                reopened.update(opening)
                result, residual, norm = candidate
                pressure = test
                break
            fraction *= 0.5
        else:
            raise ValueError(f"Darcy coupling stalled with maximum BHP mismatch {norm:g} Pa")
    raise ValueError(f"Darcy coupling iteration limit with maximum BHP mismatch {norm:g} Pa")


def solve(case: dict, template_path: str | Path, *, darcy: str | Path | None = None,
          binary: str | Path | None = None) -> dict:
    """Run a production case with a matching Darcy FIELD template as reservoir."""
    if case.get("kind") != "production" or case.get("schema_version") != 1:
        raise ValueError("expected a schema_version 1 production case")
    validate(case, binary=binary)
    reservoir = case["reservoir"]
    if reservoir.get("aquifers") or reservoir.get("schedule"):
        raise ValueError("use water cells and a single production schedule with Darcy")
    if any(s.get("controls") or s.get("shut_wells") for s in case["schedule"]):
        raise ValueError("the Darcy bridge requires open producers without separate tank controls")
    if any(w.get("min_bhp_pa") is not None for w in case["wells"]):
        raise ValueError("the Darcy bridge does not support min_bhp_pa restrictions")

    wells = {w["id"]: w for w in case["wells"]}
    source = _template(Path(template_path).read_text(encoding="utf-8"), reservoir, wells)
    tank_ids = [t["id"] for t in reservoir["tanks"]]
    fluid = {k: reservoir[k] for k in ("pvt", "density_kg_m3", "min_pressure_pa", "max_pressure_pa")}
    options = ["--blocks", ",".join(str(i + 1) for i in range(len(tank_ids))),
               "--cnv", str(DARCY_TOL), "--balance", str(DARCY_TOL), "--linear-tol", "1e-10"]
    darcy = darcy or os.environ.get("DARCY_BIN", "darcy")
    accepted, states = [], []
    bhp = {name: w["initial_bhp_pa"] for name, w in wells.items()}
    with tempfile.TemporaryDirectory() as tmp:
        deck = Path(tmp) / "trial.DATA"
        for period in case["schedule"]:
            dt = period["duration_s"] / period["steps"]
            for _ in range(period["steps"]):
                previous = states[-1] if states else None

                def evaluate(b):
                    deck.write_text(source + _step(b, dt) + "END\n", encoding="utf-8")
                    proc = subprocess.run([darcy, deck, *options], capture_output=True, text=True, timeout=60)
                    if proc.returncode:
                        raise RuntimeError(f"Darcy failed: {proc.stderr.strip()}")
                    row, state = _read(proc.stdout, proc.stderr, accepted, tank_ids, b, dt, previous)
                    _allocation(state, wells, fluid, reservoir["relperm"], binary)
                    model = dict(schema_version=1, kind="gathering", network=case["network"], fluid=fluid,
                                 rates_sm3_s=state["rates_sm3_s"],
                                 separator_pressure_pa=period["separator_pressure_pa"])
                    network = run(model, binary=binary)
                    if not 0 <= _number(network["max_abs_pressure_error_pa"]) <= TOL_PA:
                        raise ValueError("gathering link pressure mismatch exceeds tolerance")
                    residual = {w: p - _number(network["pressures_pa"][w]) for w, p in b.items()}
                    state.update(row=row, pressure_residual_pa=residual, gathering=network)
                    _exports(state, previous)
                    return state

                try:
                    state = _couple(evaluate, bhp, fluid["min_pressure_pa"], fluid["max_pressure_pa"])
                except (RuntimeError, ValueError, KeyError, TypeError) as exc:
                    raise ValueError(f"step {len(accepted) + 1}: {exc}") from exc
                bhp = state["bhp_pa"]
                source += _step(bhp, dt)
                accepted.append(state.pop("row"))
                states.append(state)
    return dict(schema_version=1, kind="darcy_production", states=states)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path, help="Rumbal production case")
    parser.add_argument("template", type=Path, help="matching Darcy FIELD template through COMPDAT")
    parser.add_argument("--darcy", help="Darcy CPU executable")
    parser.add_argument("--rumbal", help="Rumbal executable")
    args = parser.parse_args()
    try:
        model = json.loads(args.case.read_text(encoding="utf-8"))
        result = solve(model, args.template, darcy=args.darcy, binary=args.rumbal)
        print(json.dumps(result, allow_nan=False))
    except (ValueError, OSError, TypeError, KeyError, RuntimeError, subprocess.SubprocessError) as exc:
        parser.exit(2, f"coupling failed: {exc}\n")


if __name__ == "__main__":
    main()
