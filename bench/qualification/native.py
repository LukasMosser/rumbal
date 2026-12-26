"""Offline packaged CPU check for the native vertical waterflood fixture."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

BASE = "bench/native/cases/vertical_flood"
# This independent reduction is specific to these rock, PVT and completion tables.
DECK_SHA256 = "13b4870a85c747a58824ecd351c76d00011066fc2bdf9addf0a79e795b64bde3"
CASE_SHA256 = "5eb625e7ef8ee6877fc8d25ad0ddd96ebd81cff67e8171f138f552548377bac7"
COMPONENTS = ("oil", "water", "gas")
PSI = 6894.757293168361
DT = 43200.0
CONTROLS = ("rate", "rate", "bhp", "bhp", "bhp_limit", "bhp_limit")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def parse(raw):
    def pairs(items):
        obj = dict(items)
        require(len(items) == len(obj), "duplicate JSON field")
        return obj

    data = json.loads(raw, object_pairs_hook=pairs)
    canonical(data)
    return data


def equation(value, expected, tolerance, name, maxima):
    require(type(value) in (int, float) and math.isfinite(value), f"invalid {name}")
    error = abs(value - expected)
    require(error <= tolerance, f"{name} discrepancy {error:g} exceeds {tolerance:g}")
    maxima[name] = max(maxima.get(name, 0.0), error)


def quadratic(x):
    return 1 + x + x * x / 2


def properties(block):
    # FIELD PVDO linearly interpolates 1/B and 1/(B mu) on 2500 to 4700 psi.
    p = block["pressure_pa"] / PSI
    require(2500 <= p <= 4700, "pressure outside fixture PVT segment")
    f = (p - 2500) / 2200
    oil = (1 - f) / 1.12 + f / 1.085
    water = quadratic((p - 3000) * 3e-6) / 1.035
    io = (1 - f) / (1.12 * 0.0026) + f / (1.085 * 0.0028)
    iw = quadratic((p - 3000) * (3e-6 - 1.5e-6)) / (1.035 * 0.0006)
    sw = block["sw"]
    require(0.18 <= sw <= 0.68, "water saturation outside fixture SWOF interval")
    if sw <= 0.38:
        z = (sw - 0.18) / 0.2
        kro, krw = 1 - 0.45 * z, 0.1 * z
    else:
        z = (sw - 0.38) / 0.30
        kro, krw = 0.55 - 0.50 * z, 0.1 + 0.35 * z
    return oil, water, kro * io, krw * iw


def inventory(state, maxima):
    cells = state["blocks"]
    require([b["block"] for b in cells] == [1, 2, 3, 4], "invalid cell order")
    total = dict.fromkeys(COMPONENTS, 0.0)
    for block in cells:
        equation(block["so"] + block["sw"], 1, 1e-10, "saturation", maxima)
        for key in ("sg", "rs", "rv"):
            equation(block[key], 0, 1e-12, key, maxima)
        dp = block["pressure_pa"] / PSI - 3000
        pv = 1000 * 500 * 50 * 0.2 * 0.3048**3 * quadratic(5e-6 * dp)
        oil, water, _, _ = properties(block)
        total["oil"] += pv * block["so"] * oil
        total["water"] += pv * block["sw"] * water
    for k in COMPONENTS:
        equation(state["inventory_sm3"][k], total[k], 1e-6, "block_inventory_sm3", maxima)
    return total


def well_rates(state, name, maxima):
    injector = name == "IW"
    well = state["wells"][name]
    perf = well["completions"]
    blocks = [2, 4] if injector else [1, 3]
    require(well["injector"] is injector and well["phase"] == ("WATER" if injector else "OIL"),
            f"invalid role for {name}")
    require([p["block"] for p in perf] == blocks, f"invalid completions for {name}")
    require(perf[0]["head_pa"] == 0 and perf[1]["head_pa"] > 0, "invalid column head")
    for p in perf:
        cell = state["blocks"][p["block"] - 1]
        oil, water, mo, mw = properties(cell)
        # The declared connection index is converted from FIELD to SI.
        connection = 3.602993372531671e-13 if injector else 2.1884848633155332e-13
        equation(p["connection_m3"], connection, 1e-24, "connection_m3", maxima)
        drop = cell["pressure_pa"] - well["bhp_pa"] - p["head_pa"]
        if injector:
            # Displaced phases contribute total mobility. Convert to injected
            # surface water volume at the receiving cell's end pressure.
            expected = (0, connection * max(-drop, 0) * (mo / oil + mw / water) * water, 0)
        else:
            expected = (connection * max(drop, 0) * mo, connection * max(drop, 0) * mw, 0)
        for k, q in zip(COMPONENTS, expected, strict=True):
            rate = p["rate_sm3_s"][k]
            equation(rate, q, 1e-11, "completion_rate_sm3_s", maxima)
            equation(p["volume_sm3"][k], rate * DT, 1e-8, "completion_volume_sm3", maxima)
    for k in COMPONENTS:
        rate = well["rate_sm3_s"][k]
        field = state["injection_sm3_s" if injector else "production_sm3_s"][k]
        equation(rate, sum(p["rate_sm3_s"][k] for p in perf), 1e-12, "well_rate_sm3_s", maxima)
        equation(well["volume_sm3"][k], rate * DT, 1e-8, "well_volume_sm3", maxima)
        equation(field, rate, 1e-12, "field_rate_sm3_s", maxima)
    return well["rate_sm3_s"]


def envelope(result, version):
    require(result["engine_version"] == version, "native engine version mismatch")
    require(result["backend"] == "cpu" and result["kind"] == "native_production"
            and result["schema_version"] == 1, "wrong native schema, kind or backend")


def verify(case, report, version):
    canonical(report)  # Reject non-finite values even in unexamined diagnostics.
    envelope(report, version)
    require(digest(canonical(case)) == CASE_SHA256, "unexpected vertical flood case")
    require(len(report["states"]) == len(CONTROLS), "expected six accepted intervals")
    maxima = {}
    initial = previous = inventory(report["initial"], maxima)
    produced = dict.fromkeys(COMPONENTS, 0.0)
    injected = dict.fromkeys(COMPONENTS, 0.0)
    for i, (s, mode) in enumerate(zip(report["states"], CONTROLS, strict=True)):
        period = case["schedule"][i // 2]
        ctrl = period["injectors"][0]
        equation(s["time_s"], (i + 1) * DT, 1e-7, "clock_s", maxima)
        equation(s["dt_s"], DT, 1e-7, "interval_s", maxima)
        for key in ("cnv", "material_balance"):
            equation(s[key], 0, 1e-11, key, maxima)
        require(set(s["wells"]) == {"P1", "IW"} and s["modes"] == {"P1": "flowing"},
                "unexpected wells or producer status")
        prod = well_rates(s, "P1", maxima)
        inj = well_rates(s, "IW", maxima)
        bhp = s["wells"]["IW"]["bhp_pa"]
        if mode == "rate":
            equation(inj["water"], ctrl["rate_sm3_s"], 1e-12, "target_rate_sm3_s", maxima)
            require(bhp < ctrl["max_bhp_pa"], "premature injector limit")
        elif mode == "bhp":
            equation(bhp, ctrl["pressure_pa"], 1e-4, "injector_bhp_pa", maxima)
        else:
            equation(bhp, ctrl["max_bhp_pa"], 1e-4, "injector_bhp_pa", maxima)
            require(0 < inj["water"] < ctrl["rate_sm3_s"], "missing injector restriction")
        g = s["gathering"]
        sep = g["separator"]
        equation(sep["pressure_pa"], period["separator_pressure_pa"], 1e-6, "separator_pa", maxima)
        equation(g["max_abs_pressure_error_pa"], 0, 1e-5, "gathering_error_pa", maxima)
        equation(s["restriction_pa"]["P1"], 0, 1e-6, "restriction_pa", maxima)
        equation(s["bhp_pa"]["P1"], s["wells"]["P1"]["bhp_pa"], 1e-6, "producer_bhp_pa", maxima)
        equation(s["bhp_pa"]["P1"], g["pressures_pa"]["P1"], 1e-4, "coupling_pa", maxima)
        equation(s["pressure_residual_pa"]["P1"], 0, 1e-4, "coupling_pa", maxima)
        current = inventory(s, maxima)
        for k in COMPONENTS:
            out = sum(sep[f"{phase}_sm3_s"][k] for phase in COMPONENTS)
            for q in (out, sep["feed_sm3_s"][k], s["rates_sm3_s"]["P1"][k]):
                equation(q, prod[k], 1e-12, "separator_rate_sm3_s", maxima)
            # Integrate delivered rates, especially during the capped period.
            produced[k] += prod[k] * DT
            injected[k] += inj[k] * DT
            for key, total in (("produced_sm3", produced), ("injected_sm3", injected),
                               ("exported_sm3", produced)):
                equation(s[key][k], total[k], 1e-8, key, maxima)
            equation(current[k] - previous[k], (inj[k] - prod[k]) * DT,
                     1e-6, "interval_balance_sm3", maxima)
            equation(current[k] - initial[k], injected[k] - produced[k],
                     1e-6, "field_balance_sm3", maxima)
            for key in ("balance_error_sm3", "step_error_sm3", "transfer_error_sm3"):
                equation(s[key][k], 0, 1e-6, key, maxima)
        previous = current
    return maxima


def invoke(root, *arguments):
    p = subprocess.run(arguments, cwd=root, capture_output=True, timeout=120, check=False)
    require(p.returncode == 0 and not p.stderr, f"native invocation failed (exit {p.returncode})")
    return p.stdout


# A clean Python process ensures this is the extracted wrapper, including its
# relative imports, even when the checkout is present in the caller's path.
REPLAY = """
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path("python").resolve()))
from rumbal import native
command, binary, case, deck = sys.argv[1:]
model = json.loads(Path(case).read_bytes())
report = getattr(native, command)(model, deck, binary=binary, backend="cpu")
print(json.dumps(report, allow_nan=False))
"""


def audit(root):
    root = root.resolve()
    exe = "bin/rumbal-darcy" + (".exe" if os.name == "nt" else "")
    case, deck = BASE + ".json", BASE + ".DATA"
    files = (exe, case, deck, "python/rumbal/__init__.py", "python/rumbal/native.py",
             "build.json", "native/darcy-pin.json")
    hashes = {name: digest((root / name).read_bytes()) for name in files}
    hashes["native.py"] = digest(Path(__file__).read_bytes())
    build = parse((root / "build.json").read_bytes())
    pin = parse((root / "native/darcy-pin.json").read_bytes())
    require(re.fullmatch("[0-9a-f]{40}", pin["commit"]) and build["darcy_commit"] == pin["commit"],
            "Darcy revision mismatch")
    require(re.fullmatch(r"v\d+\.\d+\.\d+(?:-[\w.-]+)?", build["tag"]), "bad build tag")
    version = build["tag"][1:]
    model = parse((root / case).read_bytes())
    require(digest(canonical(model)) == CASE_SHA256, "unexpected vertical flood case")
    require(digest((root / deck).read_bytes().replace(b"\r\n", b"\n")) == DECK_SHA256,
            "unexpected vertical flood deck")
    binary = str(root / exe)
    require(invoke(root, binary, "--version").decode().strip() == f"rumbal-darcy {version}",
            "native executable version mismatch")
    for command in ("validate", "run"):
        result = parse(invoke(root, binary, command, case, deck, "--backend", "cpu"))
        envelope(result, version)
        if command == "validate":
            require(result["valid"] is True, "invalid native fixture")
        python = parse(invoke(root, sys.executable, "-I", "-S", "-B", "-c", REPLAY,
                              command, binary, case, deck))
        require(canonical(result) == canonical(python), f"native {command} interfaces disagree")
        hashes[command + ".json"] = digest(canonical(result))
    return {"manifest_version": 1, "verification": "passed", "backend": "cpu",
            "engine_version": version, "darcy_commit": pin["commit"], "sha256": hashes,
            "case": "vertical_flood", "steps": len(result["states"]), "interfaces_agree": True,
            "accepted_times_s": [s["time_s"] for s in result["states"]],
            "injector_controls": list(CONTROLS), "max_abs": verify(model, result, version),
            "independent_qualification": "pending", "field_validation": "not_established",
            "limitations": ["One synthetic four-block CPU case", "CUDA and OPM Flow not exercised"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    try:
        evidence = audit(args.root)
    except (OSError, LookupError, ValueError, TypeError, ArithmeticError,
            subprocess.SubprocessError) as exc:
        evidence = {"manifest_version": 1, "verification": "failed", "backend": "cpu",
                    "error": str(exc) if isinstance(exc, (KeyError, ValueError)) else type(exc).__name__}
    output = json.dumps(evidence, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if args.output:
        args.output.write_bytes(output.encode())
    else:
        sys.stdout.write(output)
    return 0 if evidence["verification"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
