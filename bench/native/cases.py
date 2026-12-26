"""Create full FIELD decks and SI surface schedules from shared synthetic data.

The deck defines well geometry and phases. Its one placeholder timestep is
replaced by the native driver. Build the matching tank model from the same
definitions with build() to avoid a second copy of each reservoir input.
"""
import argparse
from dataclasses import dataclass
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
if __name__ == "__main__":
    sys.path.insert(0, str(ROOT))

from bench.connected import cases as grid
from bench.production import cases as production
from bench.tank.cases import CP, DAY, PSI, STB, MSCF, Period

HERE = Path(__file__).resolve().parent / "cases"
WI_UNIT = STB * CP / (DAY * PSI)
VERTICAL = ("vertical_lift", "vertical_flood", "selective_entry")
NAMES = (*production.DESIGNS, "producer_controls", "waterflood", "dual_injection",
         "alternating", *VERTICAL)


@dataclass(frozen=True)
class Well:
    blocks: tuple[int, ...]  # one-based global indices, increasing depth
    wi: float               # FIELD connection factor per completion
    phase: str
    injector: bool = False

    @property
    def connection(self):
        return self.wi * WI_UNIT


def rate(name, target, maximum=4300):
    unit = MSCF if name == "IG" else STB
    return dict(id=name, control="rate", rate_sm3_s=target * unit / DAY, max_bhp_pa=maximum * PSI)


def build(name):
    """Return the native model, deck, reference tank model and expected completions."""
    if name not in NAMES:
        raise KeyError(name)
    spec = production.DESIGNS.get(name)
    injectors = {}
    actions = []
    if name == "producer_controls":
        spec = production.Design("three_phase", ((1, .48, 9), (3, .36, 10)),
                                 ((2, 3), (1, 5), (2, 3), (1, 4), (2, 3)))
    if name in ("waterflood", "dual_injection", "alternating"):
        spec = production.Design("waterflood", ((1, .45, 12), (4, .38, 12)),
                                 ((2, 4), (2, 5), (2, 4)), .5)
        injectors["IW"] = Well((2,), 3., "water", True)
        if name == "waterflood":
            actions = [[rate("IW", target)] for target in (400, 620, 250)]
        else:
            injectors["IG"] = Well((3,), 3., "gas", True)
            if name == "dual_injection":
                actions = [[rate("IW", q), rate("IG", g)] for q, g in
                           ((450, 240), (210, 410), (300, 150))]
            else:
                actions = [[rate("IW", 400), dict(id="IG", control="shut")],
                           [dict(id="IW", control="shut"), rate("IG", 750)],
                           [rate("IW", 550), dict(id="IG", control="shut")]]
    if name == "vertical_lift":
        spec = production.Design("countercurrent", ((1, .25, 10),), ((2, 3), (2, 4), (2, 3)), .5)
    if name == "vertical_flood":
        spec = production.Design("one", ((1, .82, 14),), ((2, 3), (2, 4), (2, 3)), .5)
        injectors["IW"] = Well((2, 4), 1.35, "water", True)
        actions = [[rate("IW", 510)], [dict(id="IW", control="bhp", pressure_pa=3700 * PSI)],
                   [rate("IW", 1700, 3500)]]

    if name == "selective_entry":
        spec = production.Design("one", ((1, .82, 15),), ((2, 4), (2, 2), (2, 4)), .25)
        injectors["IW"] = Well((2, 4), 1.35, "water", True)
        actions = [[dict(id="IW", control="bhp", pressure_pa=p * PSI)] for p in (3150, 3500, 3150)]

    tank, _ = production.inputs(spec)
    if name in ("vertical_flood", "selective_entry"):
        layers = (grid.Cell(3200, .26, k=2.), grid.Cell(3200, .38, k=1.5),
                  grid.Cell(3230, .32, k=1.), grid.Cell(3215, .43, k=2.5))
        if name == "selective_entry":
            layers = (grid.Cell(3200, .26, k=.0001), grid.Cell(3200, .38, k=.0001),
                      grid.Cell(2100, .32, k=.0001), grid.Cell(3100, .43, k=.0001))
        mesh = grid.Grid("dead", layers, (Period(1),), nz=2)
        reservoir = grid.model(mesh)
        reservoir.pop("kind")
        reservoir["schedule"] = []
        tank["reservoir"] = reservoir
    elif spec.grid == "one":
        mesh = grid.Grid("dead", (grid.Cell(3200, .24),), (Period(1),))
    else:
        mesh = grid.CASES[spec.grid]
    phase = "gas" if mesh.fluid == "wet" else "oil"
    wells = {}
    for i, (block, wi, _) in enumerate(spec.completions, 1):
        blocks = (block, block + mesh.dims[0]) if name in VERTICAL else (block,)
        wells[f"P{i}"] = Well(blocks, wi, phase)
    wells.update(injectors)
    if name == "producer_controls":
        tank["wells"][0]["min_bhp_pa"] = 5.8e6
        tank["schedule"][1]["shut_wells"] = ["P2"]
        tank["schedule"][3]["shut_wells"] = ["P1", "P2"]

    r = tank["reservoir"]
    surface = dict(kind="native_production", schema_version=1,
                   fluid={k: r[k] for k in ("pvt", "density_kg_m3", "min_pressure_pa", "max_pressure_pa")},
                   network=tank["network"], blocks=list(range(1, len(mesh.cells) + 1)),
                   wells=[{k: v for k, v in w.items() if k in ("id", "initial_bhp_pa", "min_bhp_pa")}
                          for w in tank["wells"]],
                   schedule=[dict(p) for p in tank["schedule"]])
    if actions:
        for native, period, controls in zip(surface["schedule"], tank["schedule"], actions, strict=True):
            native["injectors"] = controls
            if name in VERTICAL:
                # Multi-completion injectors require the independent end-state
                # pressure and allocation solution in compare.py.
                continue
            period["controls"] = []
            for control in controls:
                w = wells[control["id"]]
                vector = dict(oil=0., water=0., gas=0.)
                vector[w.phase] = control.get("rate_sm3_s", 0.)
                period["controls"].append(dict(tank=grid.tank_id(w.blocks[0] - 1), injection_sm3_s=vector))
    return surface, deck(mesh, wells), tank, wells


def deck(mesh, wells):
    lines = grid.deck(mesh).split("SCHEDULE\n")[0].splitlines()
    lines[0] = "-- Native coupling fixture. The external driver owns time and controls."
    lines.extend(["SCHEDULE", "WELSPECS"])
    perf, producers, injectors = [], [], []
    for name, well in wells.items():
        a = well.blocks[0] - 1
        i, j, k = mesh.ijk(a)
        end = mesh.ijk(well.blocks[-1] - 1)[2]
        lines.append(f"  {name} FIELD {i} {j} {mesh.center(a)} {well.phase.upper()} /")
        perf.append(f"  {name} {i} {j} {k} {end} OPEN * {well.wi} 0.5 /")
        if well.injector:
            injectors.append(f"  {name} {well.phase.upper()} OPEN BHP 2* 4000 /")
        else:
            producers.append(f"  {name} OPEN BHP 5* 2500 /")
    lines += ["/", "COMPDAT", *perf, "/", "WCONPROD", *producers, "/"]
    if injectors:
        lines += ["WCONINJE", *injectors, "/"]
    lines += ["TSTEP 1 /", "END"]
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    files = {}
    for name in NAMES:
        case, text, _, _ = build(name)
        files[HERE / f"{name}.json"] = json.dumps(case, indent=2, allow_nan=False) + "\n"
        files[HERE / f"{name}.DATA"] = text
    if args.check:
        if set(HERE.glob("*.json")) | set(HERE.glob("*.DATA")) != set(files):
            raise SystemExit("missing or extra native inputs")
        for path, expected in files.items():
            if path.read_text() != expected:
                raise SystemExit(f"stale native fixture {path}")
    else:
        HERE.mkdir(parents=True, exist_ok=True)
        for path, text in files.items():
            path.write_text(text)


if __name__ == "__main__":
    main()
