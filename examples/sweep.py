"""Compare seven-day forecasts at fixed separator pressures and timestep sizes."""

import csv
import json
from pathlib import Path
import sys

from rumbal import run


def main():
    case = json.loads(Path(__file__).with_name("network.json").read_text())
    separator = next(n for n in case["nodes"] if n["id"] == "separator")
    table = csv.writer(sys.stdout, lineterminator="\n")
    table.writerow(["separator_mpa", "step_hours", "initial_wells_flowing",
                    "export_m3", "balance_error_m3"])
    for pressure_mpa in (2, 4, 6, 8, 9):
        separator["model"]["pressure_pa"] = pressure_mpa * 1e6
        for step_hours in (24, 12, 6, 3):
            case["schedule"] = [{"duration_s": 7 * 86400, "steps": 168 // step_hours}]
            states = run(case)["states"]
            flowing = sum(states[0]["rates_m3_s"][well] > 0 for well in ("E1", "W1"))
            last = states[-1]
            table.writerow([pressure_mpa, step_hours, flowing,
                            f'{last["cumulative_export_m3"]:.6f}',
                            f'{last["balance_error_m3"]:.3e}'])


if __name__ == "__main__":
    main()
