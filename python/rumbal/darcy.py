"""One-step, single-producer Darcy coupling benchmark. See docs/darcy.md."""

import argparse
import csv
import io
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

from rumbal import run

PSI_PA = 0.45359237 * 9.80665 / 0.0254**2
STB_M3 = 42 * 231 * 0.0254**3
DAY_S = 86400
TOL_PA = 1.0
MARKER = "@BHP_PSIA@"


def _report(csv_text, diagnostics, bhp_pa):
    """Reject any mismatch with this specific one-step, oil-only benchmark."""
    rows = list(csv.DictReader(io.StringIO(csv_text)))
    if len(rows) != 1 or (diagnostics["accepted_steps"], diagnostics["active_cells"]) != (1, 1):
        raise ValueError("expected one Darcy cell, accepted step and report")
    row = rows[0]
    if {k for k in row if k and k.startswith("WBHP_")} != {"WBHP_P1"}:
        raise ValueError("field rates can only be used here with a single producer P1")
    inactive = ("FGPR", "FWPR", "FGIR", "FWIR", "FGPT", "FWPT", "FGIT", "FWIT")
    if any(float(row[k]) != 0 for k in inactive):
        raise ValueError("expected dry dead oil without injection")
    p = float(row["WBHP_P1"]) * PSI_PA
    pr = float(row["FPR"]) * PSI_PA
    rate = float(row["FOPR"]) * STB_M3 / DAY_S
    total = float(row["FOPT"]) * STB_M3
    error = diagnostics["inventory_error"][0]
    if not all(math.isfinite(x) for x in (pr, p, rate, total, error)):
        raise ValueError("non-finite Darcy result")
    if abs(p - bhp_pa) > 1e-4 or pr < p or rate < 0:
        raise ValueError("Darcy returned an inconsistent pressure or production rate")
    if float(row["day"]) != 1 or abs(total - rate * DAY_S) > 1e-8 or abs(error) > 1e-10:
        raise ValueError("Darcy failed the one-day volume or inventory check")
    return {
        "end_time_s": DAY_S,
        "bottomhole_pressure_pa": p,
        "reservoir_pressure_pa": pr,
        "rate_m3_s": rate,
        "volume_produced_m3": total,
        "relative_oil_inventory_error": error,
    }


def solve_example(
    template: str | Path,
    *,
    darcy: str | Path | None = None,
    binary: str | Path | None = None,
    outlet_pressure_pa: float = 200 * PSI_PA,
) -> dict:
    """Solve the supplied dead_oil.DATA.in benchmark for a fixed outlet pressure."""
    source = Path(template).read_text(encoding="utf-8")
    if source.count(MARKER) != 1:
        raise ValueError(f"the example template must contain exactly one {MARKER}")
    if not math.isfinite(outlet_pressure_pa) or outlet_pressure_pa <= 0:
        raise ValueError("outlet pressure must be positive and finite")
    darcy = darcy or os.environ.get("DARCY_BIN", "darcy")

    def trial(bhp_pa):
        # Every trial starts from the identical initial state, including rejected ones.
        deck.write_text(source.replace(MARKER, f"{bhp_pa / PSI_PA:.17g}"), encoding="utf-8")
        result = subprocess.run(
            [darcy, deck, "--cnv", "1e-11", "--balance", "1e-11"],
            text=True, capture_output=True, timeout=30,
        )
        if result.returncode:
            raise RuntimeError(f"Darcy exited {result.returncode}: {result.stderr.strip()}")
        report = _report(result.stdout, json.loads(result.stderr), bhp_pa)
        case = {
            "schema_version": 1,
            "kind": "lift",
            "liquid": {
                "density_kg_m3": 50 * 0.45359237 / 0.3048**3,
                "viscosity_pa_s": 0.001,
            },
            "pipe": {
                "length_m": 1524.0, "rise_m": 1524.0,
                "diameter_m": 0.07, "roughness_m": 0.000045,
            },
            "outlet_pressure_pa": outlet_pressure_pa,
            "rate_m3_s": report["rate_m3_s"],
        }
        required = run(case, binary=binary)["inlet_pressure_pa"]
        residual = report["bottomhole_pressure_pa"] - required
        if not math.isfinite(residual):
            raise ValueError("non-finite coupling residual")
        report.update(outlet_pressure_pa=outlet_pressure_pa, pressure_residual_pa=residual)
        return report

    with tempfile.TemporaryDirectory() as directory:
        deck = Path(directory) / "trial.DATA"
        low, high = 15 * PSI_PA, 3000 * PSI_PA
        # Evaluate both ends first, including the static limit at zero rate.
        pressure = high
        for count in range(1, 51):
            report = trial(pressure)
            residual = report["pressure_residual_pa"]
            if abs(residual) <= TOL_PA:
                return {"schema_version": 1, "kind": "darcy_example", **report, "trials": count}
            if residual > 0:
                high = pressure
            else:
                low = pressure
            if low >= high:
                raise ValueError("no flowing pressure bracket for this outlet pressure")
            pressure = low if count == 1 else (low + high) / 2
    raise RuntimeError("Darcy coupling did not converge in 50 trials")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("template", type=Path, help="path to the trusted dead_oil.DATA.in example")
    parser.add_argument("--darcy", help="Darcy executable (default DARCY_BIN or darcy)")
    parser.add_argument("--rumbal", help="Rumbal executable (default RUMBAL_BIN or rumbal)")
    parser.add_argument("--outlet-pa", type=float, default=200 * PSI_PA)
    args = parser.parse_args()
    try:
        result = solve_example(
            args.template, darcy=args.darcy, binary=args.rumbal, outlet_pressure_pa=args.outlet_pa
        )
    except (OSError, subprocess.SubprocessError, ValueError, KeyError, TypeError, RuntimeError) as exc:
        parser.exit(1, f"Darcy coupling failed: {exc}\n")
    print(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    main()
