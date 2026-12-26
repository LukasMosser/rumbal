"""Replay shipped examples and write a deterministic numerical review manifest."""
import argparse
import copy
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
COMPONENTS = ("oil", "water", "gas")
CORE = {
    "gas", "gas_history", "oil_balance", "black_oil", "connected_black_oil",
    "lift", "well", "network", "multiphase_lift", "gathering", "completion_rates",
    "production",
}
EXTENSIONS = {"thermal_lift", "surface", "history_match", "optimize"}
LIMITATIONS = {
    "gas": "Closed volumetric tank with prescribed Z table",
    "gas_history": "Synthetic regression with ideal gas and prescribed observations",
    "oil_balance": "One prescribed survey and compatible PVT",
    "black_oil": "Uniform pressure equilibrium tank",
    "connected_black_oil": "Lumped storage and prescribed connections",
    "lift": "Single incompressible liquid",
    "well": "Single liquid with linear inflow",
    "network": "Single liquid and lumped storage",
    "multiphase_lift": "Steady traverse with prescribed closure",
    "thermal_lift": "Prescribed heat transfer and thermal properties",
    "gathering": "Steady tree and ideal separator",
    "completion_rates": "Productivity scaling at fixed block state",
    "production": "Synthetic coupled tank and gathering schedule",
    "surface": "Prescribed flow directions and idealized equipment",
    "history_match": "Synthetic calibration and local identifiability",
    "optimize": "Finite choices and specified economic scenarios",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def canonical(obj):
    return json.dumps(obj, allow_nan=False, sort_keys=True, separators=(",", ":")).encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def parse(data):
    def unique(pairs):
        result = {}
        for k, v in pairs:
            require(k not in result, "duplicate JSON field")
            result[k] = v
        return result

    obj = json.loads(data, object_pairs_hook=unique)
    canonical(obj)  # Reject NaN, infinities and exponents outside binary64.
    return obj


class Checks:
    """Keep every threshold and the location of its largest absolute error."""

    def __init__(self):
        self.metrics = {}

    def check(self, metric, value, limit, location):
        require(math.isfinite(value), f"nonfinite {metric} at {location}")
        row = self.metrics.setdefault(metric, dict(limit=limit, count=0, max_abs=0.0,
                                                   worst_at=location, passed=True))
        require(limit == row["limit"], f"inconsistent threshold for {metric}")
        row["count"] += 1
        if abs(value) > row["max_abs"]:
            row.update(max_abs=abs(value), worst_at=location, passed=abs(value) <= limit)

    def vector(self, metric, values, limit, location):
        require(set(values) == set(COMPONENTS), f"incomplete components at {location}")
        for k in COMPONENTS:
            self.check(metric, values[k], limit, f"{location}/{k}")


def clock(schedule):
    t = 0.0
    for period in schedule:
        for _ in range(period["steps"]):
            t += period["duration_s"] / period["steps"]
            yield t


def reservoir(test, initial, state, where):
    # Reconstruct the cumulative component ledger independently, both for
    # the field (including aquifer storage) and each individual compartment.
    for key in ("step_error_sm3", "balance_error_sm3"):
        test.vector(key, state[key], 1e-6, where)
    for k in COMPONENTS:
        delta = (state["inventory_sm3"][k] - initial["inventory_sm3"][k]
                 + state["produced_sm3"][k] - state["injected_sm3"][k])
        if "net_inflow_sm3" in state:
            delta -= state["net_inflow_sm3"][k]
        test.check("inventory_closure_sm3", delta, 1e-6, f"{where}/{k}")
    if "tanks" in initial:
        require(len(initial["tanks"]) == len(state["tanks"]) > 0, "missing tank")
        for base, tank in zip(initial["tanks"], state["tanks"], strict=True):
            require(base["id"] == tank["id"], "tank order changed")
            reservoir(test, base, tank, f"{where}/{tank['id']}")
        for base, aq in zip(initial["aquifers"], state["aquifers"], strict=True):
            require(base["id"] == aq["id"], "aquifer order changed")
            test.check("aquifer_closure_sm3", aq["water_sm3"] + aq["influx_sm3"]
                       - base["water_sm3"], 1e-6, f"{where}/{aq['id']}")
    else:
        test.check("volume_residual_m3", state["volume_residual_m3"], 1e-7, where)
        sat = [state[k] for k in ("so", "sw", "sg")]
        require(min(sat) >= -1e-12 and max(sat) <= 1 + 1e-12, "saturation outside bounds")
        test.check("saturation_sum_error", sum(sat) - 1, 1e-10, where)


def traverse(test, report, where):
    test.check("momentum_error_pa", report["inlet_pressure_pa"] - report["outlet_pressure_pa"]
               - report["gravity_pa"] - report["friction_pa"] - report["acceleration_pa"],
               1e-5, where)
    for key in ("residual_pa", "max_segment_residual_pa"):
        test.check(key, report[key], 1e-5, where)


def facility(test, network, inputs, report, where):
    sep = report["separator"]
    for label, result in (("network", report), ("separator", sep)):
        test.vector("balance_error_sm3_s", result["balance_error_sm3_s"], 1e-11, f"{where}/{label}")
        test.check("mass_error_kg_s", result["mass_error_kg_s"], 1e-10, f"{where}/{label}")
    for k in COMPONENTS:
        feed = sum(q[k] for q in inputs.values())
        if k == "gas":
            feed += sum(l["gas_sm3_s"] for l in network.get("gas_lift", []))
        ports = sum(sep[f"{phase}_sm3_s"][k] for phase in COMPONENTS)
        test.check("feed_to_products_sm3_s", feed - ports, 1e-11, f"{where}/{k}")
        test.check("separator_feed_sm3_s", feed - sep["feed_sm3_s"][k], 1e-11, f"{where}/{k}")
    test.check("max_abs_pressure_error_pa", report["max_abs_pressure_error_pa"], 1e-5, where)
    links = report["links"]
    require(len(links) == len(network["links"]) > 0, "missing links")
    for i, spec in enumerate(network["links"]):
        key = spec["id"] if isinstance(links, dict) else i
        edge = links[key]
        pos = f"{where}/links/{key}"
        traverse(test, edge["traverse"], pos)
        test.check("pressure_error_pa", edge["pressure_error_pa"], 1e-5, pos)
        if "max_mass_rate_kg_s" in spec:
            slack = spec["max_mass_rate_kg_s"] - edge["mass_kg_s"]
            test.check("capacity_excess_kg_s", min(slack, 0), 1e-11, pos)
            test.check("regulator_complementarity", slack * edge["regulator_drop_pa"], 1e-6, pos)


def transient(test, case, report):
    kind = case["kind"]
    production = kind == "production"
    times = list(clock(case["schedule"]))
    if not production:
        times.insert(0, 0.0)
    states = report["states"]
    require(len(states) == len(times) > 0, "missing or extra timesteps")
    for i, (t, state) in enumerate(zip(times, states, strict=True)):
        where = f"states/{i}"
        test.check("clock_error_s", state["time_s"] - t, 1e-7, where)
        if kind == "network":
            test.check("rate_residual_m3_s", state["max_abs_residual_m3_s"], 1e-11, where)
            test.check("balance_error_m3", state["balance_error_m3"], 1e-6, where)
            test.check("liquid_ledger_m3", state["inventory_change_m3"]
                       + state["cumulative_export_m3"] - state["cumulative_source_m3"], 1e-6, where)
        elif production:
            reservoir(test, report["initial"], state["reservoir"], where)
            facility(test, case["network"], state["rates_sm3_s"], state["gathering"], where)
            for key in ("transfer_error_sm3", "step_error_sm3", "balance_error_sm3"):
                test.vector(key, state[key], 1e-6, where)
            for well in case["network"]["wells"]:
                target = state["gathering"]["pressures_pa"][well] + state["restriction_pa"][well]
                test.check("matched_bhp_pa", state["bhp_pa"][well] - target,
                           1e-4, f"{where}/{well}")
                test.check("pressure_residual_pa", state["pressure_residual_pa"][well],
                           1e-4, f"{where}/{well}")
            for k in COMPONENTS:
                exported = state["exported_sm3"][k]
                test.check("reservoir_to_export_sm3", exported - state["reservoir"]["produced_sm3"][k],
                           1e-6, f"{where}/{k}")
        else:
            reservoir(test, states[0], state, where)


def optimize(test, case, report):
    require(report["outcome"] == "optimal" and report["failed"] == 0, "unresolved optimization")
    candidates = report["candidates"]
    require(len(candidates) == math.prod(len(d["choices"]) for d in case["decisions"]),
            "incomplete candidate set")
    scores = {}
    seen = set()
    economics = case["economics"]
    total_weight = sum(s["weight"] for s in case["scenarios"])
    for i, candidate in enumerate(candidates):
        key = tuple(candidate["choices"][d["id"]] for d in case["decisions"])
        require(key not in seen and all(value in {c["id"] for c in d["choices"]}
                for value, d in zip(key, case["decisions"], strict=True)), "invalid choices")
        seen.add(key)
        npvs, weighted = [], []
        feasible = True
        for spec, run in zip(case["scenarios"], candidate["scenarios"], strict=True):
            where = f"candidates/{i}/{spec['id']}"
            require(run["id"] == spec["id"] and run["failure"] is None, "unresolved scenario")
            p = spec["weight"] / total_weight
            test.check("probability_error", run["probability"] - p, 1e-12, where)
            cash = previous = 0.0
            prices = spec.get("netback_per_sm3") or economics["netback_per_sm3"]
            costs = economics["injection_cost_per_sm3"]
            exported = dict.fromkeys(COMPONENTS, 0.0)
            injected = dict.fromkeys(COMPONENTS, 0.0)
            steps = run["steps"]
            require(bool(steps), "missing cash flows")
            for t, step in zip(clock(case["production"]["schedule"]), steps, strict=True):
                feasible &= not step["violations"]
                test.check("clock_error_s", step["time_s"] - t, 1e-7, where)
                dt = t - previous
                previous = t
                test.check("interval_error_s", step["dt_s"] - dt, 1e-7, where)
                export, injection = step["export_sm3_s"], step["injection_sm3_s"]
                cap = case.get("limits", {}).get("max_liquid_sm3_s")
                if cap is not None:
                    hit = any(v["constraint"] == "max_liquid_sm3_s" for v in step["violations"])
                    require(hit == (export["oil"] + export["water"] > cap),
                            "liquid capacity classification")
                for k in COMPONENTS:
                    exported[k] += dt * export[k]
                    injected[k] += dt * injection[k]
                net = dt * sum(export[k] * prices[k] - injection[k] * costs[k] for k in COMPONENTS)
                discounted = net * math.exp(-economics["discount_rate_year_inv"] * t / (365.25 * 86400))
                test.check("net_cash_error", step["net_cash"] - net, 1e-6, f"{where}/{t}")
                test.check("discount_error", step["discounted_cash"] - discounted, 1e-6, f"{where}/{t}")
                cash += discounted
            for k in COMPONENTS:
                test.check("export_error_sm3", run["exported_sm3"][k] - exported[k], 1e-6, f"{where}/{k}")
                test.check("injection_error_sm3", run["injected_sm3"][k] - injected[k], 1e-6, f"{where}/{k}")
            test.check("discounted_cash_error", run["npv"] - cash, 1e-6, where)
            npvs.append(cash)
            weighted.append(cash * p)
        require((candidate["status"] == "feasible") == feasible, "inconsistent candidate status")
        if feasible:
            value = sum(weighted) if case["objective"] == "expected_npv" else min(npvs)
            test.check("score_error", candidate["score"] - value, 1e-6, f"candidates/{i}")
            scores[i] = value
    require(bool(scores) and max(scores, key=scores.get) == report["best_index"], "wrong winner")


def numerical_checks(case, report, rerun):
    test = Checks()
    kind = case["kind"]
    if kind in {"network", "black_oil", "connected_black_oil", "production"}:
        transient(test, case, report)
    elif kind in {"gathering", "surface"}:
        facility(test, case["network"], case["rates_sm3_s"], report, kind)
        if kind == "surface":
            power = 0.0
            for edge in report["links"].values():
                if edge["machine"] is not None:
                    power += edge["machine"]["shaft_power_w"]
            for lift in report["gas_lift"].values():
                if lift["compressor"] is not None:
                    power += lift["compressor"]["shaft_power_w"]
            test.check("shaft_power_error_w", power - report["shaft_power_w"], 1e-7, kind)
            require(power <= case["network"]["max_shaft_power_w"], "exceeded shaft power")
            require(report["links"]["short"]["capacity_active"], "missing branch regulation")
    elif kind == "multiphase_lift":
        traverse(test, report, kind)
        require(len(report["profile"]) == case["pipe"]["segments"] + 1, "missing profile")
        test.check("outlet_error_pa", report["outlet_pressure_pa"] - case["outlet_pressure_pa"],
                   1e-5, kind)
        if "thermal" in case:
            heat = report["heat_balance"]
            cp = case["thermal"]["specific_heat_j_kg_k"]
            loss = report["mass_rate_kg_s"] * cp * (
                case["thermal"]["inlet_temperature_k"] - heat["outlet_temperature_k"])
            test.check("heat_error_w", loss - heat["wall_heat_loss_w"], 1e-6, kind)
            test.check("residual_w", heat["residual_w"], 1e-6, kind)
    elif kind == "gas":
        initial = case["initial_gas_sm3"]
        test.check("relative_balance_error", report["max_abs_relative_balance_error"], 1e-12, kind)
        for row, produced in zip(report["rows"], case["cumulative_production_sm3"], strict=True):
            ratio = row["pressure_pa"] / row["z"] / report["initial_p_over_z_pa"]
            test.check("depletion_error", ratio + produced / initial - 1, 1e-12, str(produced))
            test.check("inventory_error_sm3", row["remaining_gas_sm3"] + produced - initial,
                       1e-6, str(produced))
    elif kind == "gas_history":
        # The shipped ideal-gas regression has a known synthetic intercept and slope.
        test.check("initial_gas_error_sm3", report["estimated_initial_gas_sm3"] - 1e8, 1e-5, kind)
        for obs, row in zip(case["observations"], report["rows"], strict=True):
            produced = obs["cumulative_production_sm3"]
            expected = 20e6 - 0.2 * produced
            test.check("fit_error_pa", row["fitted_p_over_z_pa"] - expected, 1e-6, str(produced))
            test.check("residual_error_pa", row["residual_pa"] + expected - obs["pressure_pa"],
                       1e-6, str(produced))
    elif kind == "oil_balance":
        require(len(report["rows"]) == len(case["surveys"]) > 0, "missing survey")
        for i, row in enumerate(report["rows"]):
            volume = sum(row[f"{k}_volume_m3"] for k in COMPONENTS)
            test.check("survey_volume_error_m3", volume - row["pore_volume_m3"], 1e-9, str(i))
            test.check("withdrawal_error_m3", row["withdrawal_m3"] - row["support_m3"], 1e-9, str(i))
    elif kind == "well":
        require(report["flowing"], "expected flowing well")
        q = case["productivity_m3_s_pa"] * (
            case["reservoir_pressure_pa"] - report["bottomhole_pressure_pa"])
        test.check("inflow_error_m3_s", q - report["rate_m3_s"], 1e-12, kind)
        test.check("nodal_error_pa", report["bottomhole_pressure_pa"]
                   - report["required_lift_pressure_pa"], 1e-5, kind)
    elif kind == "lift":
        head = case["liquid"]["density_kg_m3"] * 9.80665 * case["pipe"]["rise_m"]
        test.check("head_error_pa", report["static_head_pa"] - head, 1e-6, kind)
        test.check("lift_error_pa", report["inlet_pressure_pa"] - case["outlet_pressure_pa"]
                   - head - report["friction_pa"], 1e-6, kind)
    elif kind == "completion_rates":
        half = copy.deepcopy(case)
        for sample in half["completions"]:
            sample["connection_m3"] *= 0.5
        scaled = rerun(half)["rates_sm3_s"]
        actual = report["rates_sm3_s"]
        require(set(actual) == set(scaled) == {c["id"] for c in case["completions"]},
                "missing completion")
        for name, rates in actual.items():
            for k in COMPONENTS:
                require(rates[k] > 0, "unexpected zero production")
                test.check("productivity_scaling_sm3_s", rates[k] - 2 * scaled[name][k],
                           1e-12, f"{name}/{k}")
    elif kind == "history_match":
        require(report["converged"], "calibration failed to converge")
        fit = rerun(report["fitted_model"])
        chi = [0.0, 0.0]
        for obs, row in zip(case["observations"], report["observations"], strict=True):
            path = obs["path"]
            value = fit
            for key in path.lstrip("/").split("/"):
                token = key.replace("~1", "/").replace("~0", "~")
                value = value[int(token)] if isinstance(value, list) else value[token]
            held = obs.get("holdout", False)
            require(held == row["holdout"] and path == row["path"], "observation assignment")
            test.check("prediction_error_sigma", (row["predicted"] - value) / obs["sigma"],
                       1e-8, path)
            z = (value - obs["measured"]) / obs["sigma"]
            chi[int(held)] += z * z
            test.check("standardized_residual_error", row["standardized_residual"] - z, 1e-8, path)
        test.check("fit_chi_error", report["data_chi_square"] - chi[0], 1e-8, kind)
        test.check("holdout_chi_error", report["holdout_chi_square"] - chi[1], 1e-8, kind)
        if case.get("model", {}).get("kind") == "gas":
            # The supplied ideal-gas example has three exact calibration points,
            # a withheld point two standard deviations away and a 6 MPa forecast.
            require(report["data_rank"] == 2, "calibration lost rank")
            test.check("synthetic_fit_chi_square", chi[0], 1e-8, kind)
            test.check("synthetic_holdout_chi_error", chi[1] - 4, 1e-6, kind)
            test.check("synthetic_forecast_error_pa", report["forecasts"][0]["predicted"] - 6e6,
                       1.0, kind)
    elif kind == "optimize":
        optimize(test, case, report)
    else:
        raise ValueError(f"no registered numerical checks for {kind}")
    require(bool(test.metrics), "no numerical evidence")
    return test.metrics


def executable(root, override=None):
    if override:
        return Path(override).resolve()
    filename = "rumbal.exe" if os.name == "nt" else "rumbal"
    if (root / "bin" / filename).is_file():
        return root / "bin" / filename
    if os.environ.get("RUMBAL_BIN"):
        return Path(os.environ["RUMBAL_BIN"]).resolve()
    return root / "target" / "release" / filename


def run_cli(binary, *args):
    p = subprocess.run([binary, *args], capture_output=True, timeout=120, check=False)
    require(p.returncode == 0 and not p.stderr, f"CLI {args[0]} failed (exit {p.returncode})")
    return p.stdout


def wrapper(path):
    # Load the designated package even when an installed copy is on sys.path.
    spec = importlib.util.spec_from_file_location("rumbal", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def audit_case(path, binary, api, version):
    raw = path.read_bytes()
    row = {"file": f"examples/{path.name}", "input_sha256": digest(raw),
           "limitation": LIMITATIONS.get(path.stem), "verification": "failed"}
    try:
        case = parse(raw)
        expected = "multiphase_lift" if path.stem == "thermal_lift" else path.stem
        require(path.stem in CORE | EXTENSIONS, "unregistered example")
        require(case["kind"] == expected and case["schema_version"] == 1, "unexpected model")
        if path.stem == "thermal_lift":
            require("thermal" in case, "missing heat model")
        row["kind"] = expected
        checked = parse(run_cli(binary, "validate", path))
        require(checked.get("valid") is True, "validation failed")
        require(canonical(checked) == canonical(api.validate(case, binary=binary)),
                "Python and CLI validation disagree")
        result = parse(run_cli(binary, "run", path))
        require(result["kind"] == expected, "unexpected report kind")
        for response in (checked, result):
            require(response["engine_version"] == version and response["schema_version"] == 1,
                    "engine or schema mismatch")
        row["report_sha256"] = digest(canonical(result))
        require(canonical(result) == canonical(api.run(case, binary=binary)),
                "Python and CLI reports disagree")
        require(canonical(case) == canonical(parse(raw)), "input mutated")
        row["interfaces_agree"] = True
        metrics = numerical_checks(case, result, lambda model: api.run(model, binary=binary))
        row["checks"] = metrics
        row["failed_checks"] = [name for name, check in metrics.items() if not check["passed"]]
        if not row["failed_checks"]:
            row["verification"] = "passed"
    except (ValueError, ArithmeticError, LookupError, TypeError, AttributeError,
            OSError, subprocess.SubprocessError) as exc:
        row["error"] = str(exc) if isinstance(exc, (KeyError, ValueError)) else type(exc).__name__
    return row


def audit(root, binary, require_all=False):
    root = root.resolve()
    binary = binary.resolve()
    api_file = root / "python" / "rumbal" / "__init__.py"
    metadata = root / "build.json"
    evidence = {
        "manifest_version": 1,
        "verification": "failed",
        "independent_qualification": "pending",
        "field_validation": "not_established",
        "limitations": [
            "Synthetic fixture verification only",
            "Both interfaces execute the same engine",
            "No fresh native Darcy, CUDA or OPM Flow comparison",
            "Independent engineering review and blind field evidence outstanding",
        ],
        "sha256": {"audit.py": digest(Path(__file__).read_bytes()),
                   "binary": digest(binary.read_bytes()),
                   "python/rumbal/__init__.py": digest(api_file.read_bytes())},
    }
    version = run_cli(binary, "--version").decode().strip()
    require(version.startswith("rumbal ") and len(version.split()) == 2, "invalid CLI version")
    version = version.split()[1]
    evidence["engine_version"] = version
    if metadata.is_file():
        raw = metadata.read_bytes()
        build = parse(raw)
        require(build["tag"] == "v" + version, "archive and engine versions disagree")
        evidence["sha256"]["build.json"] = digest(raw)
        evidence["archive"] = {k: build[k] for k in ("tag", "commit", "target")}
    elif (root / "Cargo.toml").is_file():
        for name in ("Cargo.toml", "Cargo.lock"):
            evidence["sha256"][name] = digest((root / name).read_bytes())
        declared = re.search(r'^version\s*=\s*"([^"]+)"', (root / "Cargo.toml").read_text(
            encoding="utf-8"), flags=re.M)
        require(declared and declared[1] == version, "source and engine versions disagree")
    else:
        raise ValueError("missing build.json or Cargo.toml for version check")
    files = sorted((root / "examples").glob("*.json"))
    names = {path.stem for path in files}
    required = CORE | EXTENSIONS if require_all else CORE
    evidence["required"] = sorted(required)
    evidence["missing"] = sorted(required - names)
    evidence["absent_extensions"] = sorted(EXTENSIONS - names)
    api = wrapper(api_file)
    cases = [audit_case(path, binary, api, version) for path in files]
    evidence["cases"] = cases
    evidence["passed"] = sum(row["verification"] == "passed" for row in cases)
    if not evidence["missing"] and cases and evidence["passed"] == len(cases):
        evidence["verification"] = "passed"
    return evidence


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT, help="checkout or extracted release")
    parser.add_argument("--binary", type=Path, help="override release executable")
    parser.add_argument("--output", type=Path, help="JSON manifest, defaults to stdout")
    parser.add_argument("--require-all", action="store_true", help="require the complete RC suite")
    args = parser.parse_args()
    sys.dont_write_bytecode = True
    root = args.root.resolve()
    try:
        manifest = audit(root, executable(root, args.binary), args.require_all)
    except (ValueError, OSError, LookupError, TypeError, ImportError, subprocess.SubprocessError) as exc:
        manifest = {"manifest_version": 1, "verification": "failed",
                    "independent_qualification": "pending", "field_validation": "not_established",
                    "error": str(exc) if isinstance(exc, (KeyError, ValueError)) else type(exc).__name__}
    content = json.dumps(manifest, indent=2, allow_nan=False, sort_keys=True) + "\n"
    if args.output:
        args.output.write_bytes(content.encode())
    else:
        sys.stdout.write(content)
    return 0 if manifest["verification"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
