"""Build the interactive field figures from the numerical audit, without web dependencies."""
import csv
import json
from pathlib import Path


def read(folder, name):
    return json.loads((folder/name).read_text(encoding="utf8"))


def table(path):
    with path.open(encoding="utf8") as stream:
        return list(csv.DictReader(stream))


def render(folder):
    study = read(folder, "reservoir.json")
    grid = read(folder, "grid-logical.json")
    columns = folder/"columns.csv"
    if columns.exists():
        grid["static"] = read(folder, "grid-summary.json")
        grid["surface"] = [[int(c["i"]), int(c["j"]), round(float(c["depth"]), 1)]
                           for c in table(columns)]
        if len(grid["surface"]) != grid["static"]["columns"]:
            raise ValueError("Missing map columns")
    dates = table(folder/"field-history.csv")
    curves = {}
    for key in study["scenarios"]:
        regional = table(folder/key/"regions.csv")
        curves[key] = {"field": [[round(float(row[k]), 4) for k in ("eclipse", key, "single")]
                                 for row in dates]}
        for name in study["groups"]:
            seq = [r for r in regional if r["tank"] == name]
            if [r["date"] for r in seq] != [r["date"] for r in dates]:
                raise ValueError("Chart alignment does not match the numerical report")
            curves[key][name] = [[round(float(r[k]), 5) for k in (
                "reference", "pressure", "sw_reference", "sw", "water_export_reference",
                "water_export")] for r in seq]
    gauged = read(folder, "wells.json")
    series = table(folder/"gauge-comparison.csv")
    for well, test in gauged["tests"].items():
        test["daily"] = [[r["date"], *[round(float(r[k]), 3) if r[k] else None
                         for k in ("observed_bar", "baseline", "survey")]]
                         for r in series if r["well"] == well and r["holdout"] == "True"]
    rates = [[round(float(r[k+"_sm3_day"]), 3) if r[k+"_sm3_day"] else None
              for k in ("oil", "water", "injection", "gas")] for r in dates]
    net = [[round(float(r[k+"_net_water_in_sm3"])-float(r["matched_net_water_in_sm3"]), 3)
            for k in ("raw", "adjusted")] for r in dates]
    data = dict(grid=grid, study=study, wells=gauged, curves=curves, dates=[r["date"] for r in dates],
                rates=rates, net=net)
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False).replace("<", r"\u003c")
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf8")
    (folder/"index.html").write_text(template.replace("__PAYLOAD__", payload), encoding="utf8")


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    render(p.parse_args().folder)
