"""From Rumbal run python3 examples/usage/examples.py production well
Use no case names to run everything, or --list for case names.
Start inside a trusted Rumbal checkout or set RUMBAL_ROOT.
"""

import json
import os
import sys
from pathlib import Path

# Start in the project or extracted candidate. Set RUMBAL_ROOT to use another path.
start = Path(os.environ.get("RUMBAL_ROOT", ".")).resolve()
ROOT = next(
    (
        p
        for p in [start, *start.parents]
        if (p / "examples/gas.json").is_file() and (p / "python/rumbal/__init__.py").is_file()
    ),
    None,
)
if ROOT is None:
    raise FileNotFoundError("Start inside Rumbal or set RUMBAL_ROOT to its folder.")
sys.path.insert(0, str(ROOT / "python"))
import rumbal
from rumbal import native

BIN = ROOT / ("bin" if (ROOT / "build.json").exists() else "target/release")
suffix = ".exe" if os.name == "nt" else ""
ENGINE = BIN / ("rumbal" + suffix)
DARCY = BIN / ("rumbal-darcy" + suffix)
DAY = 86_400
MPA = 1_000_000


def load(name):
    return json.loads((ROOT / "examples" / (name + ".json")).read_text(encoding="utf-8"))


def solve(case):
    rumbal.validate(case, binary=ENGINE)
    return rumbal.run(case, binary=ENGINE)


def demo_gas():
    """Forecast dry-gas pressure.

    Start with 100 million standard m³ at 20 MPa. Use the tabulated gas compressibility
    factor Z to forecast pressure at each cumulative withdrawal. The ideal-gas rerun
    isolates the effect of Z.
    """
    case = load("gas")
    real = solve(case)
    ideal = solve({**case, "z": {"model": "ideal"}})
    print("Produced (million Sm³)    Table (MPa)    Ideal (MPa)")
    for a, b in zip(real["rows"], ideal["rows"], strict=True):
        print(
            f"{a['cumulative_production_sm3'] / 1e6:>21.1f} {a['pressure_pa'] / MPA:>14.3f} {b['pressure_pa'] / MPA:>14.3f}"
        )


def demo_gas_history():
    """Estimate gas initially in place.

    Fit a straight line to pressure divided by Z versus cumulative gas production. The
    production-axis intercept estimates initial gas in this closed, volumetric example.
    """
    fit = solve(load("gas_history"))
    print(f"Gas initially in place  {fit['estimated_initial_gas_sm3'] / 1e6:.2f} million Sm³")
    print(f"Pressure RMSE           {fit['rmse_pa'] / MPA:.3f} MPa")
    print(f"R²                      {fit['r_squared']:.5f}")


def demo_oil_balance():
    """Audit a material-balance survey.

    At the measured pressure of 15 MPa, compare underground withdrawal with expansion and
    aquifer support. The survey supplies pressure. Use black_oil to predict it.
    """
    survey = solve(load("oil_balance"))["rows"][-1]
    for field in (
        "withdrawal_m3",
        "oil_expansion_m3",
        "gas_cap_expansion_m3",
        "rock_and_water_expansion_m3",
        "aquifer_volume_m3",
        "support_m3",
        "balance_error_m3",
    ):
        print(f"{field:<30} {survey[field]:>8.2f} m³")


def demo_black_oil():
    """Forecast a three-phase tank.

    Produce oil and gas while injecting water for ten days. Read the initial state and
    subsequent equilibria. Check the oil, water and gas inventories independently.
    """
    states = solve(load("black_oil"))["states"]
    print("Day     MPa      So      Sw      Sg")
    for s in states:
        assert abs(s["so"] + s["sw"] + s["sg"] - 1) < 1e-10
    for s in states[::5]:
        print(
            f"{s['time_s'] / DAY:3.0f}  {s['pressure_pa'] / MPA:6.2f}  {s['so']:.4f}  {s['sw']:.4f}  {s['sg']:.4f}"
        )
    for fluid, error in states[-1]["balance_error_sm3"].items():
        assert abs(error) < 1e-6
        print(f"{fluid} absolute balance error < 1e-6 Sm³")


def demo_connected_black_oil():
    """Track communication and aquifer influx.

    Produce from the west tank for five days, then shut the producer. The east tank
    remains connected to a finite aquifer. Inspect the pressures and cumulative water
    supplied by the aquifer.
    """
    states = solve(load("connected_black_oil"))["states"]
    print("Day    West MPa    East MPa    Influx Sm³")
    for s in states[::5]:
        p = {t["id"]: t["pressure_pa"] / MPA for t in s["tanks"]}
        q = s["aquifers"][0]["influx_sm3"]
        print(f"{s['time_s'] / DAY:3.0f}  {p['west']:10.3f}  {p['east']:10.3f}  {q:12.3f}")
    link = states[-1]["connections"][0]
    print(
        f"Oil transfer from {link['from']} to {link['to']}  {link['transfer_sm3']['oil']:.2f} Sm³"
    )


def demo_lift():
    """Calculate tubing pressure at a fixed rate.

    Move 0.01 m³/s of liquid through 1,800 m of pipe with 1,500 m of rise. Separate the
    static head from friction to see the pressure required at the inlet.
    """
    case = load("lift")
    r = solve(case)
    print(f"Outlet        {case['outlet_pressure_pa'] / MPA:7.3f} MPa")
    for key in ("static_head_pa", "friction_pa", "inlet_pressure_pa"):
        print(f"{key:<18} {r[key] / MPA:7.3f} MPa")


def demo_well():
    """Find the flowing operating point.

    Set reservoir pressure to 21 MPa and vary the outlet pressure. The solver matches
    inflow to tubing lift. Check the flowing flag because the requested backpressure may
    stop production.
    """
    case = load("well")
    print("Outlet MPa    Flowing    Rate m³/d    BHP MPa")
    for p in (2, 5, 9):
        r = solve({**case, "outlet_pressure_pa": p * MPA})
        print(
            f"{p:10}  {str(r['flowing']):>9}  {r['rate_m3_s'] * DAY:11.2f}  {r['bottomhole_pressure_pa'] / MPA:9.3f}"
        )


def demo_multiphase_lift():
    """Calculate a multiphase pressure traverse.

    Specify standard component rates and the downstream pressure. Inspect how local phase
    volumes change along the 2,200 m pipe. Gas holdup is a local volume fraction.
    """
    r = solve(load("multiphase_lift"))
    print("Position m    MPa    Gas holdup")
    for station in r["profile"][::8]:
        print(
            f"{station['distance_m']:10.0f}  {station['pressure_pa'] / MPA:6.3f}  {station['holdup']['gas']:10.2%}"
        )
    print(f"Required inlet  {r['inlet_pressure_pa'] / MPA:.3f} MPa")


def demo_thermal_lift():
    """Add heat transfer and gas slip.

    This is a second multiphase_lift case. A 345 K inlet exchanges heat with a 285 K
    environment. Compare the original heat transfer coefficient with an insulated pipe
    while keeping the same flow case.
    """
    case = load("thermal_lift")
    for u in (25, 0):
        thermal = {**case["thermal"], "heat_transfer_w_m2_k": u}
        r = solve({**case, "thermal": thermal})
        h = r["heat_balance"]
        print(
            f"U={u:2} W/(m² K)    outlet {h['outlet_temperature_k']:.2f} K    loss {h['wall_heat_loss_w'] / 1000:.2f} kW"
        )


def demo_completion_rates():
    """Allocate standard component rates.

    Use completion pressure, saturation, connection factor and bottomhole pressure to
    calculate the individual rates for two producers. The gas component includes dissolved
    gas.
    """
    r = solve(load("completion_rates"))
    print("Well   Oil Sm³/d    Water Sm³/d    Gas Sm³/d")
    for well, q in r["rates_sm3_s"].items():
        print(f"{well:4}  {q['oil'] * DAY:9.2f}  {q['water'] * DAY:13.2f}  {q['gas'] * DAY:11.2f}")


def demo_network():
    """Forecast a single-liquid network.

    Two wells share a manifold and an export line. Follow seven days of operation with a
    pressure change and a change in fluid supply. Export is a cumulative liquid volume.
    """
    states = solve(load("network"))["states"]
    print("Day    Manifold MPa    Export m³")
    for s in states:
        print(
            f"{s['time_s'] / DAY:3.0f}    {s['pressures_pa']['manifold'] / MPA:12.3f}    {s['cumulative_export_m3']:9.2f}"
        )
    assert abs(states[-1]["balance_error_m3"]) < 1e-6
    print("Final absolute balance error < 1e-6 m³")


def demo_gathering():
    """Combine well streams and flash a separator.

    Use two known inlet streams and set the separator to 5 MPa. Calculate manifold
    backpressure and trace the oil component into both the liquid oil and gas outlets.
    """
    r = solve(load("gathering"))
    sep = r["separator"]
    print(f"Manifold         {r['pressures_pa']['manifold'] / MPA:.3f} MPa")
    print(f"Oil feed         {sep['feed_sm3_s']['oil'] * DAY:.2f} Sm³/d")
    print(f"Oil in liquid    {sep['oil_sm3_s']['oil'] * DAY:.2f} Sm³/d")
    print(f"Oil in gas       {sep['gas_sm3_s']['oil'] * DAY:.2f} Sm³/d")


def demo_surface():
    """Inspect lift power and parallel flowlines.

    Check the pump, gas-lift compressor and a regulated short branch. The regulator
    absorbs excess pressure when the branch reaches its 2 kg/s capacity.
    """
    r = solve(load("surface"))
    print(f"Shaft power  {r['shaft_power_w'] / 1000:.3f} kW")
    for name in ("short", "long"):
        pipe = r["links"][name]
        print(
            f"{name:5}  {pipe['mass_kg_s']:.2f} kg/s    capacity active {pipe['capacity_active']}"
        )
    print(f"Short-branch regulator drop  {r['links']['short']['regulator_drop_pa'] / 1000:.3f} kPa")


def demo_production():
    """Link separator pressure to reservoir production.

    Three tanks feed two wells and a common separator. Compare the scheduled pressure
    increase on days 4–6 with a second run held at 3 MPa. Rerunning the same model
    separates the schedule effect from depletion.
    """
    case = load("production")
    states = solve(case)["states"]
    print("Day   Sep MPa   P1 BHP MPa   Field oil Sm³/d")
    for s in states:
        sep = s["gathering"]["separator"]["pressure_pa"]
        oil = sum(q["oil"] for q in s["rates_sm3_s"].values())
        print(
            f"{s['time_s'] / DAY:3.0f} {sep / MPA:9.1f} {s['bhp_pa']['P1'] / MPA:12.3f} {oil * DAY:17.2f}"
        )
    flat = [{**period, "separator_pressure_pa": 3 * MPA} for period in case["schedule"]]
    other = solve({**case, "schedule": flat})["states"]
    base = states[-1]["exported_sm3"]["oil"]
    constant = other[-1]["exported_sm3"]["oil"]
    print(f"Eight-day oil export    scheduled {base:.2f} Sm³    constant {constant:.2f} Sm³")
    print(f"Difference  {constant - base:+.2f} Sm³")


def demo_vertical_flood():
    """Run a multi-completion Darcy waterflood.

    Use the JSON controls and matching FIELD deck together. Read accepted half-day steps
    and the split between injector completions. The adapter reports SI values. This
    example uses CPU.
    """
    base = ROOT / "bench/native/cases/vertical_flood"
    case = json.loads(base.with_suffix(".json").read_text(encoding="utf-8"))
    deck = base.with_suffix(".DATA")
    native.validate(case, deck, binary=DARCY, backend="cpu")
    r = native.run(case, deck, binary=DARCY, backend="cpu")
    print("Day    IW BHP MPa    Water Sm³/d")
    for s in r["states"]:
        iw = s["wells"]["IW"]
        print(
            f"{s['time_s'] / DAY:3.1f}    {iw['bhp_pa'] / MPA:10.3f}    {iw['rate_sm3_s']['water'] * DAY:11.3f}"
        )
    last = r["states"][-1]
    for perf in last["wells"]["IW"]["completions"]:
        print(f"Block {perf['block']}    {perf['rate_sm3_s']['water'] * DAY:.3f} Sm³/d")
    print(f"Cumulative oil export  {last['exported_sm3']['oil']:.3f} Sm³")


def demo_history_match():
    """Calibrate a model and propagate uncertainty.

    Use three synthetic pressures to fit initial pressure and gas volume. Hold back the
    fourth observation, then estimate pressure at 70 million Sm³ of withdrawal. The
    standard error measures local parameter uncertainty.
    """
    fit = solve(load("history_match"))
    if not fit["converged"]:
        raise RuntimeError("The fit did not converge")
    model = fit["fitted_model"]
    print(f"Initial pressure  {model['initial_pressure_pa'] / MPA:.3f} MPa")
    print(f"Initial gas       {model['initial_gas_sm3'] / 1e6:.3f} million Sm³")
    print(f"Holdout χ²        {fit['holdout_chi_square']:.3f}")
    forecast = fit["forecasts"][0]
    print(f"Forecast          {forecast['predicted'] / MPA:.3f} MPa")
    if forecast["standard_error"] is not None:
        print(f"Standard error    {forecast['standard_error'] / MPA:.3f} MPa")
    assert abs(solve(model)["rows"][-1]["pressure_pa"] - forecast["predicted"]) < 1


def demo_optimize():
    """Choose a schedule under uncertainty.

    Compare six linked pressure and support choices over two scenarios. Distinguish
    capacity violations from failed solves. Inspect the best feasible choice and the worst
    scenario. Values use synthetic currency.
    """
    r = solve(load("optimize"))
    print(f"Feasible {r['feasible']}    infeasible {r['infeasible']}    failed {r['failed']}")
    if r["outcome"] != "optimal":
        raise RuntimeError(r["outcome"])
    best = r["candidates"][r["best_index"]]
    print("Controls", best["choices"])
    print("Separator MPa", [p["separator_pressure_pa"] / MPA for p in r["best_schedule"]])
    print(f"Expected NPV  {best['expected_npv']:,.2f}")
    print(f"Worst NPV     {best['worst_npv']:,.2f}")


DEMOS = {
    "gas": demo_gas,
    "gas_history": demo_gas_history,
    "oil_balance": demo_oil_balance,
    "black_oil": demo_black_oil,
    "connected_black_oil": demo_connected_black_oil,
    "lift": demo_lift,
    "well": demo_well,
    "multiphase_lift": demo_multiphase_lift,
    "thermal_lift": demo_thermal_lift,
    "completion_rates": demo_completion_rates,
    "network": demo_network,
    "gathering": demo_gathering,
    "surface": demo_surface,
    "production": demo_production,
    "vertical_flood": demo_vertical_flood,
    "history_match": demo_history_match,
    "optimize": demo_optimize,
}

if __name__ == "__main__":
    names = sys.argv[1:] or list(DEMOS)
    if names == ["--list"]:
        for name, demo in DEMOS.items():
            print(f"{name:25} {demo.__doc__.splitlines()[0]}")
        sys.exit()
    for name in names:
        if name not in DEMOS:
            raise SystemExit(f"Unknown case {name!r}. See --list.")
    for name in names:
        print(f"\n{name}  |  {DEMOS[name].__doc__.splitlines()[0]}")
        DEMOS[name]()
