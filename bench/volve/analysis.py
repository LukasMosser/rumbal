"""Assemble the offline Volve verification report from the comparison CSVs and figures."""

import argparse
from base64 import b64encode
import csv
from datetime import date, timedelta
import json
from math import isfinite
from pathlib import Path
from string import Template


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def rows(path):
    with path.open(newline="", encoding="utf8") as stream:
        yield from csv.DictReader(stream)


def image(path):
    mime = "svg+xml" if path.suffix == ".svg" else "png"
    return f"data:image/{mime};base64,{b64encode(path.read_bytes()).decode()}"


def series(folder, parity=False):
    """Retain exact matched days. Missing measurements stay missing."""
    model, ref = ("metal", "cpu") if parity else ("darcy", "flow")
    days = {}
    for row in rows(folder/"cells.csv"):
        day = float(row["day"])
        state = days.setdefault(day, dict(day=day, cells={}, field={}, balance={}, perf={}))
        name = row["field"]
        if name in state["cells"] or not isfinite(day) or day < 0:
            raise ValueError("Duplicate cell statistic or invalid time")
        state["cells"][name] = dict(
            n=int(row["n"]), at=[int(row[k]) for k in ("i", "j", "k")],
            **{k: float(row[k]) for k in ("max_abs", "mae", "bias", "worst_signed")},
            a=float(row[model]), b=float(row[ref]))
    for state in days.values():
        if not {"pressure", "sw", "sg", "so"} <= state["cells"].keys():
            raise ValueError("Incomplete primary cell statistics")
    if not days:
        raise ValueError("No matched cell times")
    for row in rows(folder/"field.csv"):
        if float(row["day"]) in days:
            days[float(row["day"])]["field"][row["vector"]] = [
                float(row[k]) for k in (model, ref)]
    completion_csv = "completions.csv" if parity else "effective-completions.csv"
    for row in rows(folder/completion_csv):
        day = float(row["day"])
        if day not in days or row.get("status", "both") != "both":
            continue
        maxima = days[day]["perf"]
        for key in ("pressure_bara", "oil_sm3_day", "water_sm3_day", "gas_sm3_day"):
            delta = float(row["delta_"+key])
            if key not in maxima or abs(delta) > abs(maxima[key]["delta"]):
                maxima[key] = dict(delta=delta, well=row["well"],
                                   at=[int(row[k]) for k in ("i", "j", "k")])
    if not parity:
        for row in rows(folder/"balance.csv"):
            if float(row["day"]) in days:
                days[float(row["day"])]["balance"][row["component"]] = [
                    float(row[k+"_sm3"]) for k in (model, ref)]
    return [days[d] for d in sorted(days)]


def aligned_days(runs):
    times = [s["day"] for s in runs["cpu"]]
    if (not times or times[0] != 0 or times != [s["day"] for s in runs["metal"]]
            or times[1:] != [s["day"] for s in runs["parity"]]):
        raise ValueError("Expected shared Flow endpoints with separate initialization")
    return times


def build(root, window="through131"):
    full, tanks, fit = [root/("volve-"+d) for d in ("full", "upscale", "joint")]
    grid = read(full/"grid.json")
    source = full/window
    runs = {k: series(source/k, k == "parity") for k in ("cpu", "metal", "parity")}
    runs["explicit"] = series(full/"explicit")
    cpu, metal = [read(source/k/"summary.json") for k in ("cpu", "metal")]
    explicit = read(full/"explicit"/"summary.json")
    scores = read(tanks/"summary.json")
    history = read(fit/"summary.json")
    graph = scores["grid"]
    if not (grid["darcy_cells"] == grid["flow_cells"] == graph["cells"] == grid["common_cells"]
            and grid["flow_links"] == grid["darcy_links"] == grid["common"] == graph["links"]):
        raise ValueError("Grid and upscaling use different active sets")
    for states in runs.values():
        if any(s["cells"]["pressure"]["n"] != grid["common_cells"] for s in states):
            raise ValueError("Not all cells compared")
    times = aligned_days(runs)
    if any(a["unmatched_flow"] or a["paired_summary"] != len(times)-1 for a in (cpu, metal)):
        raise ValueError("Incomplete common comparison window")
    up = scores["scores"]["matched"]
    early, late = [history["scores"][part]["fitted"] for part in ("early", "late")]
    s = runs["cpu"]
    pmax = max(x["cells"]["pressure"]["max_abs"] for x in s)
    swmax = max(x["cells"]["sw"]["max_abs"] for x in s)
    columns = [[int(r["i"]), int(r["j"]), round(float(r["connected_pv"])/float(r["total_pv"]), 3)]
               for r in rows(tanks/"columns.csv")]
    payload = json.dumps({"runs": runs, "columns": columns}, allow_nan=False,
                         separators=(",", ":")).replace("<", r"\u003c")
    plots = [(full/"grid.svg", "Flow and Darcy connectivity"),
             (source/"cpu"/"crossflow.svg", "Well crossflow"),
             (tanks/"connectivity.svg", "Hydraulic connectivity"),
             (tanks/"pressure.svg", "Upscaled pressure"),
             (fit/"joint.png", "Joint calibration and holdout")]
    def figure(idx):
        path, title = plots[idx]
        return f'<div class="figure"><img loading="lazy" src="{image(path)}" alt="{title}"></div>'

    def on_day(key, day, col="pressure"):
        return next(r["cells"][col]["mae"] for r in runs[key] if r["day"] == day)

    def clock(label, audit):
        stats = audit["backend"]
        return (f'<tr><th>{label}</th><td>{audit["paired_summary"]}</td>'
                f'<td>{stats["accepted"]}</td><td>{len(audit["unmatched_darcy"])}</td>'
                f'<td>{stats["rejected"]}</td></tr>')

    oil = cpu["effective_connections"]["oil_sm3_day"]
    exchange = next(row for row in rows(source/"cpu"/"exchange.csv")
                    if row["well"] == oil["well"] and row["phase"] == "oil"
                    and float(row["day"]) == oil["day"])
    effective = next(row for row in rows(source/"cpu"/"effective-exchange.csv")
                     if row["well"] == oil["well"] and row["phase"] == "oil"
                     and float(row["day"]) == oil["day"])
    ppar = max(x["cells"]["pressure"]["max_abs"] for x in runs["parity"])
    last = runs["cpu"][-1]
    injector = cpu["effective_wells"]["WWIR"]
    water = cpu["effective_connections"]["water_sm3_day"]
    page = Template(Path(__file__).with_suffix(".html").read_text()).substitute(
        finish=(date(2007, 12, 31)+timedelta(days=times[-1])).strftime("%d %b %Y"),
        werror=f'{abs(injector["worst_signed"]):.6f}',
        wday=f'{water["day"]:g}', watmax=f'{abs(water["worst_signed"]):.2f}',
        inj=f'{last["field"]["FWIR"][0]:,.3f}', injref=f'{last["field"]["FWIR"][1]:,.3f}',
        parmax=f"{ppar:.3f}", qcpu=f'{float(exchange["darcy_exchange"]):,.1f}',
        eff=f'{float(effective["flow_exchange"]):.3f}', wefac=effective["wefac"],
        qflow=f'{float(exchange["flow_exchange"]):.2f}',
        payload=payload, ncell=f'{grid["common_cells"]:,}', links=f'{grid["common"]:,}',
        bridges=grid["bridges"]["n"], offlayer=f'{grid["off_layer"]["n"]:,}',
        trans=f'{grid["all"]["max_relative"]:.2e}', end=f"{times[-1]:g}",
        count=cpu["paired_summary"], initial=f'{s[0]["cells"]["pressure"]["max_abs"]:.3g}',
        pmax=f"{pmax:.3f}", swmax=f"{swmax*100:.2f}", d1=f'{on_day("cpu", 1):.5f}',
        e1=f'{on_day("explicit", 1):.5f}', nprod=f'{metal["backend"]["metal_products"]:,}',
        eend=f'{runs["explicit"][-1]["day"]:g}',
        clocks=clock("CPU", cpu)+clock("Metal", metal)+clock("Replay", explicit),
        paired=f'{cpu["connection_counts"]["both"]:,}', extra=cpu["connection_counts"]["flow_only"],
        qmax=f'{abs(oil["worst_signed"]):.1f}', qday=f'{oil["day"]:g}', qwell=oil["well"],
        gridfig=figure(0), wellfig=figure(1), topofig=figure(2), upfig=figure(3), fitfig=figure(4),
        groups=graph["components"], connected=f'{100*graph["connected_pv"]/graph["total_pv"]:.1f}',
        old=f'{up["previous"]["all"]["field"]["mae_bar"]:.2f}',
        new=f'{up["partitioned"]["all"]["field"]["mae_bar"]:.2f}',
        fitn=history["intervals_used_for_fit"], early=f'{early["pressure_bar.all"]["mae"]:.2f}',
        late=f'{late["pressure_bar.all"]["mae"]:.2f}',
        earlyg=f'{early["gauge_bar.all"]["mae"]:.2f}', lateg=f'{late["gauge_bar.all"]["mae"]:.2f}')
    dest = full/"index.html"
    dest.write_text(page, encoding="utf8")
    return dest


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path("output"))
    p.add_argument("--window", default="through131")
    args = p.parse_args()
    print(build(args.root, args.window))
