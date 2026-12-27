"""Validate the Volve oil-entry study and render an offline comparison."""
import argparse
from base64 import b64encode
import csv
import json
from math import isfinite
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "results/oil-entry"
CASES = {"base": "Original", "linear": "Linear only", "seeded": "Predictor",
         "confirm": "Predictor · tight", "retry": "Retry only"}
PAIRS = ("cpu", "metal", "parity")
DAYS = (1, 4, 7.5, 11, 21, 31, 41, 51, 57, 61, 66, 68.5, 71, 81, 91, 101, 111, 121, 125, 131)
FIELDS = ("pressure", "sw", "sg", "rs")
RATES = ("oil", "water", "gas")


def read(path):
    with path.open(newline="", encoding="utf8") as stream:
        return list(csv.DictReader(stream))


def value(row, key):
    x = float(row[key])
    if not isfinite(x):
        raise ValueError(f"Nonfinite {key} at day {row['day']}")
    return x


def validate(rows):
    expected = {(case, pair, day) for case in CASES for pair in PAIRS for day in DAYS}
    for row in rows:
        key = row["case"], row["comparison"], value(row, "day")
        if key not in expected or int(row["pairs"]) != 202:
            raise ValueError(f"Unexpected step or completion count at {key}")
        expected.remove(key)
        for field in FIELDS:
            if not 0 <= value(row, field + "_mae") <= value(row, field + "_max_abs"):
                raise ValueError(f"Invalid {field} error at {key}")
            address = row[field + "_ijk"]
            if not re.fullmatch(r"[0-9]+/[0-9]+/[0-9]+", address) or any(
                not 1 <= int(x) <= n for x, n in zip(address.split("/"), (108, 100, 63))
            ):
                raise ValueError(f"Invalid cell at {key}")
        for rate in RATES:
            if not 0 <= value(row, "if4_" + rate + "_peak") <= value(row, rate + "_peak"):
                raise ValueError(f"Invalid {rate} error at {key}")
        for who in ("darcy", "flow"):
            for component in "OWG":
                col = who + "_" + component
                if (row[col] != "" if key[1] == "parity" else value(row, col) < 0):
                    raise ValueError(f"Invalid component ledger at {key}")
    if expected:
        raise ValueError("Missing matched step")


def summarize(root):
    """Reduce five sets of flow_compare CSVs to absolute errors in engineering units."""
    rows = []
    for case in CASES:
        addresses = None
        for pair in PAIRS:
            folder = root / case / pair
            cells = read(folder / "cells.csv")
            parity = pair == "parity"
            rates = read(folder / ("completions.csv" if parity else "effective-completions.csv"))
            shared = [r for r in rates if r["status"] == "both"]
            keys = {(value(r, "day"), r["well"], r["i"], r["j"], r["k"]) for r in shared}
            if len(keys) != len(shared) or len(keys) != 4040 or (addresses is not None and keys != addresses):
                raise ValueError(f"Completion mismatch in {folder}")
            addresses = keys
            ledger = [] if parity else read(folder / "balance.csv")
            for day in DAYS:
                row = dict(case=case, comparison=pair, day=float(day))
                for field in FIELDS:
                    state, = [r for r in cells if r["field"] == field and value(r, "day") == day]
                    if int(state["n"]) != 183545:
                        raise ValueError("Missing active cells")
                    for metric in ("max_abs", "mae"):
                        row[field + "_" + metric] = value(state, metric) * (100 if field in ("sw", "sg") else 1)
                    row[field + "_ijk"] = "/".join(state[k] for k in "ijk")
                paired = [r for r in shared if value(r, "day") == day]
                well = [r for r in paired if r["well"] == "I-F-4"]
                if len(well) != 43:
                    raise ValueError("Incomplete I-F-4 comparison")
                row["pairs"] = len(paired)
                for rate in RATES:
                    for prefix, subset in (("", paired), ("if4_", well)):
                        row[prefix + rate + "_peak"] = max(
                            abs(value(r, "delta_" + rate + "_sm3_day")) for r in subset)
                for component in "OWG":
                    if not parity:
                        entry, = [r for r in ledger if r["component"] == component and value(r, "day") == day]
                        if value(entry, "start_day") != 1:
                            raise ValueError("Expected ledger origin at day 1")
                    for who in ("darcy", "flow"):
                        row[who + "_" + component] = "" if parity else abs(value(entry, who + "_scaled"))
                rows.append(row)
    validate(rows)
    return rows


def render(rows):
    validate(rows)
    table = []
    for case, label in CASES.items():
        backend = [r for r in rows if r["case"] == case and r["comparison"] != "parity"]
        parity = [r for r in rows if r["case"] == case and r["comparison"] == "parity"]
        peaks = [max(value(r, k + "_max_abs") for r in parity) for k in ("sw", "pressure", "sg")]
        peaks.extend(max(value(r, k) for r in backend) for k in ("sw_max_abs", "if4_water_peak"))
        peaks.append(max(value(r, "darcy_" + c) for r in backend for c in "OWG"))
        table.append(f"<tr><th>{label}</th>" + "".join(f"<td>{x:.5g}</td>" for x in peaks) + "</tr>")
    keys = ("case", "comparison", "day", "sw_max_abs", "sw_ijk", "pressure_max_abs")
    series = [{k: r[k] for k in keys} for r in rows]
    parts = {
        "__SERIES__": json.dumps(series).replace("<", r"\u003c"),
        "__CASES__": json.dumps(CASES),
        "__PEAKS__": "\n".join(table),
        "__FIGURE__": b64encode((ARCHIVE / "front.svg").read_bytes()).decode("ascii"),
        "__DAYS__": "".join(f'<option{" selected" if day == 57 else ""}>{day:g}</option>' for day in DAYS),
    }
    html = (HERE / "oil_entry.html").read_text(encoding="utf8")
    for key, content in parts.items():
        if html.count(key) != 1:
            raise ValueError(f"Missing or duplicated template marker {key}")
        html = html.replace(key, content)
    return html


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="Self-contained HTML report")
    parser.add_argument("--verify-exports", type=Path, help="Compare full local CSV exports to the recorded results")
    args = parser.parse_args()
    rows = read(ARCHIVE / "steps.csv")
    if args.verify_exports and [{k: str(v) for k, v in row.items()} for row in summarize(args.verify_exports)] != rows:
        raise ValueError("Local exports differ from the archived comparison")
    html = render(rows)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(html, encoding="utf8")
    print(f"Verified {len(rows)} comparisons across {len(DAYS)} endpoints")
