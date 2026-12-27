"""Regional controls and linked live-oil volumes derived from the 2016 Volve printout."""
from datetime import date
from io import BufferedReader, BytesIO
from itertools import islice, product
from math import fsum
from zipfile import ZipFile

import rumbal

from . import field, reference as ref
from .workbook import verified_bytes

# Combine each main producer and its neighbouring injector. Keep the NW prospect
# separate and collect the three initially water-filled volumes in one cell.
GROUPS = {"F12": (1, 3, 8, 11), "F14": (2, 4), "NW": (6, 10), "Water": (5, 7, 9)}
COMP = field.COMPONENTS
BAR = ref.BAR
DATUM = 337.  # EQUIL, 3060 m. Compare changes after applying a fixed offset per compartment.
CUTOFF = "2013-01-01"


def table(lines, keyword):
    for line in lines:
        if line.strip() == b"1: " + keyword:
            break
    else:
        raise ValueError(f"Missing {keyword!r}")
    rows = []
    for line in lines:
        values = line[3:].partition(b"--")[0].strip()
        if values.rstrip(b"/"):
            rows.append(tuple(map(float, values.rstrip(b"/").split())))
        if values.endswith(b"/"):
            return rows
    raise ValueError("Truncated saturation table")


def interp(curve, x, col):
    for a, b in zip(curve, curve[1:]):
        if b[0] >= x:
            return a[col] + (b[col]-a[col]) * max(0., (x-a[0])/(b[0]-a[0]))
    return curve[-1][col]


def relperm(lines):
    oil, gas, water = (table(lines, key) for key in (b"SOF3", b"SGFN", b"SWFN"))
    swc = water[1][0]
    def pair(rows, offset, col):
        # Preserve knots of both piecewise linear curves on each two-phase axis.
        knots = {round(s, 9) for s, *_ in rows}
        knots.update(round(1-offset-s, 9) for s, *_ in oil if 0 <= 1-offset-s <= 1)
        return [dict(s=s, kr=interp(rows, s, 1), kro=interp(oil, 1-offset-s, col)) for s in sorted(knots)]
    return dict(water_oil=[r for r in pair(water, 0, 1) if r["s"] >= swc],
                gas_oil=pair(gas, swc, 2))


def reports(lines, history):
    """Stream the complete blocks. Match report ordinal, date and FIP number."""
    result = []
    for line in lines:
        if not line.startswith(b"  BALANCE  AT"):
            continue
        _, idx, day, month, year = next(lines).split()[:5]
        stamp = date(int(year), ref.MONTHS.index(month)+1, int(day)).isoformat()
        if len(result) >= len(history) or int(idx) != len(result) or stamp != history[len(result)]["date"]:
            raise ValueError(f"Mismatched regional reports at {stamp}")
        cells = {}
        for line in lines:
            tag = line.strip()
            if tag.startswith(b": FIPNUM  REPORT REGION"):
                region = int(tag.split()[4])
                if region in cells:
                    raise ValueError("Duplicate FIP region")
                block = list(islice(lines, 10))
                def amounts(index, label):
                    return dict(zip(COMP, ref._totals(block[index], label)))
                cells[region] = dict(pressure=float(block[0].split()[3]),
                                     inventory=amounts(5, b"CURRENTLY IN PLACE"),
                                     exported=amounts(7, b"OUTFLOW TO OTHER REGIONS"),
                                     out=amounts(8, b"OUTFLOW THROUGH WELLS"),
                                     balance=amounts(9, b"MATERIAL BALANCE ERROR."))
            if tag.startswith(b":  RESERVOIR VOLUMES"):
                break
            if tag.startswith(b"BALANCE  AT"):
                raise ValueError("Missing reservoir volumes")
        if set(cells) != set(range(1, 12)):
            raise ValueError(f"Missing FIP regions on {stamp}")
        for _ in range(6):
            next(lines)
        for region in range(1, 12):
            index, pv, oil, water, gas, hc = next(lines).strip().strip(b":").split(b":")
            if int(index) != region or float(pv) <= 0:
                raise ValueError("Regional pore volumes misaligned")
            cells[region].update(pv=float(pv), water=float(water), gas=float(gas), hc=float(hc))
        result.append(dict(date=stamp, cells=cells))
    if len(result) != len(history):
        raise ValueError("Incomplete regional history")
    return result


def load(archive, history):
    raw = verified_bytes(archive, ref.URL, ref.SHA256, 25_000_000)
    with ZipFile(BytesIO(raw)) as z, BufferedReader(z.open("VOLVE_2016.PRT")) as lines:
        curves = relperm(lines)
        return curves, reports(lines, history)


def aggregate(cells, group):
    members = [cells[i] for i in GROUPS[group]]
    def total(k):
        return fsum(r[k] for r in members)
    pv = total("pv")
    # Trace oil entering a water region can make its printed PAV unrepresentative.
    weight = "pv" if group == "Water" else "hc"
    result = dict(pressure=fsum(r[weight]*r["pressure"] for r in members)/total(weight),
                  pv=pv, hc=total("hc"), sw=total("water")/pv, sg=total("gas")/pv)
    for key in ("inventory", "out", "exported"):
        result[key] = {c: fsum(r[key][c] for r in members) for c in COMP}
    return result


def grouped(reports):
    return [dict(date=s["date"], cells={k: aggregate(s["cells"], k) for k in GROUPS}) for s in reports]


def audit_print(reports):
    """The printed regional error has sign initial minus current minus cumulative outflows."""
    worst = {}
    for step in reports:
        for i, cell in step["cells"].items():
            start = reports[0]["cells"][i]["inventory"]
            for c in COMP:
                signed = cell["balance"][c]
                gap = start[c] - cell["inventory"][c] - cell["exported"][c] - cell["out"][c] - signed
                # Five independent rounded quantities with unit resolution have an
                # integer discrepancy of at most floor(5/2) standard cubic metres.
                if abs(gap) > 2:
                    raise ValueError(f"Inconsistent regional {c} balance on {step['date']} in region {i}")
                if c not in worst or abs(signed) > abs(worst[c]["signed_sm3"]):
                    worst[c] = dict(region=i, date=step["date"], signed_sm3=signed)
    return worst


def controls(changes):
    out = []
    for name, delta in changes.items():
        if any(delta.values()):
            out.append(dict(tank=name, injection_sm3_s={c: max(0., -delta[c]) for c in COMP},
                            withdrawal_sm3_s={c: max(0., delta[c]) for c in COMP}))
    return out


def schedule(history):
    result = []
    for a, b in zip(history, history[1:]):
        dt = field.DAY * (date.fromisoformat(b["date"]) - date.fromisoformat(a["date"])).days
        if dt <= 0:
            raise ValueError("Report dates must increase")
        rates = {k: {c: (b["cells"][k]["out"][c]-a["cells"][k]["out"][c])/dt
                     for c in COMP} for k in GROUPS}
        result.append(dict(steps=1, duration_s=dt, controls=controls(rates)))
    return result


def base_model(pvt, curves, history, binary):
    cell = field.tank(pvt, binary)
    tanks = []
    for name, s in history[0]["cells"].items():
        u = s["inventory"]
        rs = u["gas"]/u["oil"] if u["oil"] else 0.
        cell["initial"].update(pressure_pa=DATUM*BAR, rs=rs, sw=.5)
        cell["rock"]["pore_volume_m3"] = 1.
        unit = rumbal.run(cell, binary=binary)["states"][0]["inventory_sm3"]
        o, w = (0.5*u[c]/unit[c] for c in ("oil", "water"))
        tanks.append(dict(id=name, depth_m=3060., initial=dict(cell["initial"], sw=w/(o+w)),
                          rock=dict(cell["rock"], pore_volume_m3=o+w)))
    return dict(schema_version=1, kind="connected_black_oil", min_pressure_pa=50*BAR,
                max_pressure_pa=500*BAR, pvt=pvt, relperm=curves, tanks=tanks,
                density_kg_m3=dict(oil=882., water=1101.3, gas=1.09956), schedule=schedule(history))


def connect(model, main, north, support):
    # All five distinct group pairs in the static grid, including the 8–9 contact.
    edges = [("F12", "F14", main), ("F14", "NW", north),
             *((k, "Water", support) for k in ("F12", "F14", "NW"))]
    return dict(model, connections=[{"from": i, "to": j, "transmissibility_m3": t}
                                    for i, j, t in edges])


def verify_edges(pairs):
    owner = {i: k for k, ids in GROUPS.items() for i in ids}
    edges = set()
    for row in pairs:
        a, b = (owner[int(row["fipnum_"+side])] for side in ("a", "b"))
        if a != b and float(row["trans_sum"]) > 0:
            edges.add(frozenset([a, b]))
    graph = connect({}, 1., 1., 1.)
    if edges != {frozenset((edge["from"], edge["to"])) for edge in graph["connections"]}:
        raise ValueError("Compartment topology differs from the static grid")


def mapping(grid):
    """A whole production or injection stream must belong to exactly one group."""
    assigned = {}
    for name, well in grid["wells"].items():
        if well["workbook"] is None:
            continue
        groups = {g for g, ids in GROUPS.items() if any(i in ids for i in well["regions"])}
        key = well["workbook"], name.startswith("P-")
        if len(groups) != 1 or key in assigned:
            raise ValueError(f"No unique completion assignment for {name}")
        assigned[key] = groups.pop()
    return assigned


def workbook_schedule(rows, assigned, history, *, adjusted):
    """Rebin each well-day once, using half-open intervals at report dates."""
    dates = [date.fromisoformat(s["date"]) for s in history]
    calendar = {}
    for key in GROUPS:
        selected = [r for r in rows if assigned[r.well, r.producer] == key]
        calendar[key] = field.daily(selected, dates[0], dates[-1])
    days = list(calendar["F12"])
    schedule = []
    for start, stop in zip(dates, dates[1:]):
        length = (stop-start).days
        if length <= 0:
            raise ValueError("Report dates must increase")
        offset = (start-dates[0]).days
        interval = days[offset:offset+length]
        changes = {}
        for group, ts in calendar.items():
            values = {c: fsum(ts[d][c] for d in interval) for c in COMP}
            values["water"] -= fsum(ts[d]["injection"]*(field.factor(d) if adjusted else 1.)
                                    for d in interval)
            changes[group] = {c: values[c]/(length*field.DAY) for c in COMP}
        schedule.append(dict(steps=1, duration_s=length*field.DAY, controls=controls(changes)))
    return schedule


def comparisons(report, history, field_history, stride=1):
    """Align at common endpoints. PAV uses each model's current HCPV."""
    if len(report["states"]) != 1 + stride * (len(history)-1):
        raise ValueError("Different report counts")
    start = date.fromisoformat(history[0]["date"])
    result = []
    for state, ref_step, whole in zip(report["states"][::stride], history, field_history, strict=True):
        stamp = ref_step["date"]
        dt = (date.fromisoformat(stamp)-start).days*field.DAY
        if stamp != whole["date"] or state["time_s"] != dt:
            raise ValueError("Misaligned report date")
        block = {}
        for tank in state["tanks"]:
            k = tank["id"]
            actual = ref_step["cells"][k]
            pressure = tank["pressure_pa"]/BAR - DATUM + history[0]["cells"][k]["pressure"]
            block[k] = dict(pressure=pressure, reference=actual["pressure"],
                            sw=tank["sw"], sw_reference=actual["sw"], sg=tank["sg"],
                            sg_reference=actual["sg"], hc=tank["pore_volume_m3"]*(1-tank["sw"]))
            for c in COMP:
                block[k][c] = tank["inventory_sm3"][c]
                block[k][c+"_reference"] = actual["inventory"][c]
                block[k][c+"_export"] = -tank["net_inflow_sm3"][c]
                block[k][c+"_export_reference"] = actual["exported"][c]
        avg = fsum(b["pressure"]*b["hc"] for b in block.values())/fsum(b["hc"] for b in block.values())
        result.append(dict(date=stamp, pressure=avg, reference=whole["pressure_bar"], cells=block))
    return result


def metrics(rows):
    scores = {}
    for k in ["field", *GROUPS]:
        seq = rows if k == "field" else [dict(date=r["date"], **r["cells"][k]) for r in rows]
        score = field.errors(seq, "pressure", "reference")
        if k != "field":
            for phase in ("sw", "sg"):
                score[phase+"_mae"] = fsum(abs(s[phase]-s[phase+"_reference"]) for s in seq)/len(seq)
        scores[k] = score
    return scores


def calibrate(model, history, field_history, binary):
    """Use a finite, reproducible search. Pass only the prefix to the solver."""
    count = sum(s["date"] < CUTOFF for s in history)
    if count < 2 or count >= len(history):
        raise ValueError("Need records both before and after the split")
    prefix = dict(model, schedule=model["schedule"][:count-1])
    candidates = []
    for ts in product((2e-11, 5e-11, 1e-10), (5e-13, 2e-12, 1e-11), (1e-12, 5e-12, 2.5e-11)):
        candidate = dict(main=ts[0], north=ts[1], support=ts[2])
        try:
            report = rumbal.run(connect(prefix, *ts), binary=binary)
        except rumbal.RumbalError as exc:
            candidates.append(dict(**candidate, failure=str(exc)))
            continue
        scores = metrics(comparisons(report, history[:count], field_history[:count])[1:])
        loss = fsum(scores[k]["mae_bar"] for k in ("F12", "F14", "NW"))/3
        candidates.append(dict(**candidate, loss_bar=loss))
    best = min((c for c in candidates if "loss_bar" in c), key=lambda c: c["loss_bar"])
    return connect(model, best["main"], best["north"], best["support"]), candidates, best
