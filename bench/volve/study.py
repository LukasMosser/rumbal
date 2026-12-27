"""Rebuild Volve regional cases, the stand-alone Darcy audit and the well study."""
import argparse
import os
from pathlib import Path
import re
import shutil
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "python"))

import rumbal
from . import atlas, completions, darcy, field, geometry, reference, regions, wells, workbook
from .__main__ import save_csv, save_json


def lift_study(observations, pvt, binary, out):
    """Compare both geometries on exactly the same well-days. Log all failures."""
    records, tests, failed = [], {}, []
    for well in geometry.GAUGE_MD:
        rows = []
        saved = False
        for r in observations[well]:
            row = {k: r[k] for k in ("well", "date", "holdout", "observed_bar", "wellhead_bar",
                                      "oil_sm3_day", "water_sm3_day", "gas_sm3_day", "water_cut")}
            for name, builder in (("baseline", wells.lift_case), ("survey", geometry.lift_case)):
                case = builder(r, pvt)
                try:
                    result = rumbal.run(case, binary=binary)
                except rumbal.RumbalError as e:
                    row[name] = None
                    failed.append(dict(model=name, date=r["date"], well=well, reason=str(e)))
                    continue
                row[name] = result["inlet_pressure_pa"]/reference.BAR
                if name == "survey" and r["holdout"] and not saved:
                    save_json(out / f"lift-{well[5:]}-{r['date']}.json", case)
                    saved = True
            rows.append(row)
        paired = [r for r in rows if r["holdout"] and None not in (r["survey"], r["baseline"])]
        tests[well] = dict(geometry=geometry.profile(well), rate_test=geometry.rate_test(well),
                           **{k: field.errors(paired, k, "observed_bar") for k in ("baseline", "survey")})
        records.extend(rows)
    save_csv(out/"gauge-comparison.csv", records)
    save_csv(out/"rate-tests.csv", [dict(well=well, **p) for well, d in tests.items()
                                    for p in d["rate_test"]["points"]])
    paired = [r for r in records if r["holdout"] and None not in (r["survey"], r["baseline"])]
    return dict(tests=tests, failed=failed, source=geometry.DDR_URL, sha256=geometry.DDR_SHA256,
                **{k: field.errors(paired, k, "observed_bar") for k in ("baseline", "survey")})


def periods(rows):
    return dict(all=rows[1:], early=[r for r in rows[1:] if r["date"] < regions.CUTOFF],
                late=[r for r in rows[1:] if r["date"] >= regions.CUTOFF])


def trial(name, model, groups, hist, binary, directory):
    out = directory / name
    out.mkdir(exist_ok=True)
    save_json(out/"rumbal.json", model)
    report = rumbal.run(model, binary=binary)
    compare = regions.comparisons(report, groups, hist)
    dates = [r["date"] for r in compare]
    save_csv(out/"regions.csv", [dict(date=s["date"], tank=k, **v)
                                for s in compare for k, v in s["cells"].items()])
    verification = darcy.compare(model, report, out, dates=dates)
    if not verification["passed"]:
        raise ValueError(f"{name} failed Darcy comparison, see {out/'darcy-summary.json'}")
    metrics = {k: regions.metrics(v) for k, v in periods(compare).items()}
    metrics["darcy"] = verification
    print(name, f"{metrics['all']['field']['mae_bar']:.3f} bar MAE vs ECLIPSE",
          f"{verification['maxima']['pressure_pa']:.3g} Pa max gap vs Darcy", flush=True)
    return compare, metrics


def reference_audit(hist, groups):
    result = {}
    for c in field.COMPONENTS:
        for key in ("out", "exported"):
            shifted = [(sum(g[key][c] for g in s["cells"].values())-(h[c] if key == "out" else 0.),
                        s["date"]) for h, s in zip(hist, groups, strict=True)]
            value, stamp = max(shifted, key=lambda t: abs(t[0]))
            result[f"{key}_{c}"] = dict(signed_sm3=value, date=stamp)
    return result


def cumulative_water(case):
    """Net injection (+) at report endpoints, including signed allocation credits."""
    result = [0.]
    for _, net in darcy.steps(case):
        result.append(result[-1] - sum(t["water"] for t in net.values()))
    return result


def reservoir(pvt, hist, curves, reports, rows, grid, binary, out):
    printed = regions.audit_print(reports)
    groups = regions.grouped(reports)
    assignment = regions.mapping(grid)
    model = regions.base_model(pvt, curves, groups, binary)
    matched, candidates, best = regions.calibrate(model, groups, hist, binary)
    data, scores, water = {}, {}, {}
    for key in ("matched", "adjusted", "raw"):
        case = matched if key == "matched" else dict(matched, schedule=regions.workbook_schedule(
            rows, assignment, groups, adjusted=key == "adjusted"))
        data[key], scores[key] = trial(key, case, groups, hist, binary, out)
        water[key] = cumulative_water(case)
    # Repeat the matched calculation with two equal substeps per report.
    fine = dict(matched, schedule=[dict(p, steps=2) for p in matched["schedule"]])
    finer = regions.comparisons(rumbal.run(fine, binary=binary), groups, hist, stride=2)
    refine = max((abs(b["cells"][k]["pressure"]-a["cells"][k]["pressure"]), k, a["date"])
                 for a, b in zip(data["matched"], finer, strict=True) for k in regions.GROUPS)
    # The original one-tank replay uses rounded field totals instead of summed regional totals.
    _, trajectory, single, _ = field.simulate(rows, pvt, hist, binary)
    field_rows = [dict(date=v["date"], eclipse=v["eclipse_bar"], single=v["matched_bar"],
                       **{k+"_sm3_day": v[k] for k in field.STREAMS},
                       **{k+"_net_water_in_sm3": a[i] for k, a in water.items()},
                       **{k: seq[i]["pressure"] for k, seq in data.items()})
                  for i, v in enumerate(single)]
    save_csv(out/"field-history.csv", field_rows)
    save_csv(out/"reference.csv", [dict(date=r["date"], region=i, pressure_bar=c["pressure"],
             pore_volume_m3=c["pv"], sw=c["water"]/c["pv"], sg=c["gas"]/c["pv"],
             **{f"{k}_{component}_sm3": c[k][component] for component in field.COMPONENTS
                for k in ("out", "inventory", "exported", "balance")})
             for r in reports for i, c in r["cells"].items()])
    save_csv(out/"completions.csv", grid["connections"])
    summary = dict(groups=regions.GROUPS, cutoff=regions.CUTOFF, best=best, candidates=candidates,
                   reference_check=reference_audit(hist, groups), printed_balance=printed,
                   refinement=dict(max_bar=refine[0], tank=refine[1], date=refine[2]),
                   one_tank={k: field.errors(v, "single", "eclipse") for k, v in periods(field_rows).items()},
                   scenarios=scores)
    return summary, trajectory


def notes(out):
    """Keep local links navigable even when only the result folder is copied."""
    for name in ("README", "connected", "geometry", "grid", "darcy", "completions"):
        body = (HERE / (name+".md")).read_text(encoding="utf8")
        body = body.replace("](README.md)", "](single.md)")
        body = re.sub(r"\[([^]]+)\]\((?!https?://)([^)]+\.(?:rs|py|json))\)", r"\1 (\2)", body)
        destination = "single" if name == "README" else name
        (out / (destination+".md")).write_text(body, encoding="utf8")
    (out / "README.md").write_text(
        "# Volve in four compartments\n\n"
        "Open [the interactive study](index.html) offline. Read [the analysis](connected.md) "
        "for assumptions, commands and sources. The [single-tank notes](single.md) describe "
        "the separate baseline study.\n\n"
        "Run `rumbal run matched/rumbal.json` from this directory for the matched case. "
        "Use [the Darcy driver](darcy.md) for the four-cell deck.\n", encoding="utf8")


def run(args):
    out = args.output
    out.mkdir(exist_ok=True, parents=True)
    pvt, hist = reference.load(args.archive, download=args.download)
    rows, source = workbook.load(args.xlsx, download=args.download)
    curves, reports = regions.load(args.archive, hist)
    grid = completions.load(args.archive)
    if args.grid_results:
        regions.verify_edges(atlas.table(args.grid_results / "region_pairs.csv"))
        for name in ("columns.csv", "region_pairs.csv"):
            shutil.copyfile(args.grid_results / name, out / name)
        shutil.copyfile(args.grid_results / "summary.json", out / "grid-summary.json")
    elif any((out / name).exists() for name in ("columns.csv", "region_pairs.csv", "grid-summary.json")):
        raise ValueError("Use --grid-results or a fresh output directory to avoid stale grid data")
    summary, trajectory = reservoir(pvt, hist, curves, reports, rows, grid, args.binary, out)
    summary.update(workbook=source, simulation=dict(url=reference.URL, sha256=reference.SHA256))
    save_json(out/"grid-logical.json", {k: v for k, v in grid.items() if k != "connections"})
    save_json(out/"reservoir.json", summary)
    observations, _ = wells.observations(rows, trajectory)
    lift = lift_study(observations, pvt, args.binary, out)
    save_json(out/"wells.json", lift)
    atlas.render(out)
    notes(out)
    print(f"Survey geometry MAE {lift['survey']['mae_bar']:.3f} bar on {lift['survey']['n']} paired test days")
    print(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true", help="Fetch missing pinned public inputs")
    parser.add_argument("--xlsx", type=Path, default=ROOT/"target/volve/production.xlsx")
    parser.add_argument("--archive", type=Path, default=ROOT/"target/volve/2016.zip")
    parser.add_argument("--output", type=Path, default=ROOT/"target/volve/connected")
    parser.add_argument("--grid-results", type=Path, help="Optional static results from bench.volve.grid")
    exe = "rumbal.exe" if os.name == "nt" else "rumbal"
    parser.add_argument("--binary", default=os.environ.get("RUMBAL_BIN", ROOT/"target/release"/exe))
    run(parser.parse_args())
