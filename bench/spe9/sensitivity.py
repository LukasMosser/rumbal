"""Isolate the SPE9 producer crossflow setting on the fixed Flow clock.

The same Darcy CPU trajectory is compared to two Flow runs. The diagnostic
variant disallows reverse flow on all producers. Never replace the published
deck comparison with this variant.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re

if __package__:
    from . import flow
else:
    import flow

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def _digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            sha.update(chunk)
    return sha.hexdigest()


def _sources(folder, cpu):
    """Verify the two runs have identical settings except WELSPECS item 10."""
    sources = {"cpu_jsonl_sha256": _digest(cpu)}
    meta = {}
    for label in ("matched", "closed"):
        base = folder / label
        m = meta[label] = json.loads((base / "meta.json").read_text())
        if m["exit"] != 0:
            raise ValueError(f"failed Flow run {label}")
        for name in ("SPE9.DATA", "SPE9.UNRST", "SPE9.UNSMRY", "SPE9.SMSPEC"):
            if _digest(base / name) != m["output"][name]:
                raise ValueError(f"{label} {name} does not match the run manifest")
        sources[label] = dict(deck_sha256=m["output"]["SPE9.DATA"],
                              restart_sha256=m["output"]["SPE9.UNRST"])
    for key in ("version", "inputs", "command"):
        if meta["matched"][key] != meta["closed"][key]:
            raise ValueError(f"Flow {key} differs between the runs")
    original = (folder / "matched/SPE9.DATA").read_bytes()
    changed, count = re.subn(rb"(?m)^([ \t]*'PRODU\d+'[ \t]+.*?\b60)[ \t]*/",
                             rb"\1 2* 'NO' /", original)
    if count != 25 or changed != (folder / "closed/SPE9.DATA").read_bytes():
        raise ValueError("expected only 25 changes of the producer crossflow setting")
    sources["flow"] = meta["matched"]["version"]
    return sources


def _compare(ref, cpu, controls):
    if (cpu["backend"] != "cpu" or cpu["day"] != ref["day"] or cpu["dt"] != ref["dt"]
            or cpu["wells"].keys() != ref["wells"].keys()):
        raise ValueError("expected matching CPU and Flow intervals and wells")
    day = ref["day"]
    result = dict(pressure_psi=0., sw=0., sg=0., so=0., well_bhp_psi=0.,
                  injection_stb_day=abs(cpu["injection"][1] - ref["injection"][1]),
                  completion_oil_stb_day=0., completion_water_stb_day=0., completion_gas_mscf_day=0.)
    for x, y in zip(cpu["blocks"], ref["blocks"], strict=True):
        if x[0] != y[0] or not all(map(math.isfinite, x[1:4])):
            raise ValueError("invalid CPU block or block ordering")
        dp, dw, dg = x[1]-y[1], x[2]-y[2], x[3]-y[3]
        result["pressure_psi"] = max(result["pressure_psi"], abs(dp))
        result["sw"] = max(result["sw"], abs(dw))
        result["sg"] = max(result["sg"], abs(dg))
        result["so"] = max(result["so"], abs(dw+dg))
    reversed_count = 0
    for name, w in ref["wells"].items():
        c = cpu["wells"][name]
        inj = w["injector"]
        if c["injector"] != inj or not math.isfinite(c["bhp"]):
            raise ValueError(f"invalid CPU well {name}")
        limit = 4000. if inj else 1000.
        margin = (limit - w["bhp"]) if inj else (w["bhp"] - limit)
        if w["bhp_limited"] and abs(margin) > 1e-6:
            raise ValueError(f"inconsistent BHP for {name}, day {day}")
        if margin < -1e-6:
            controls["bhp_limit_violations"].append(dict(
                day=day, well=name, limit_psi=limit, flow_bhp_psi=w["bhp"],
                cpu_bhp_psi=c["bhp"], flow_rate=w["rate"][int(inj)]))
        if w["bhp_limited"] != (abs(c["bhp"] - limit) <= 1e-6):
            controls["mode_differences_vs_cpu"] += 1
        if inj:
            if not w["bhp_limited"] or not 0 < w["rate"][1] <= 5000.:
                raise ValueError(f"unexpected INJE1 control at day {day}")
            controls["injector_bhp"] += 1
        else:
            target = 100. if 300 < day <= 360 else 1500.
            q = w["rate"][0]
            if q <= 0:
                raise ValueError(f"inactive producer {name}, day {day}")
            controls["max_oil_overshoot_stb_day"] = max(controls["max_oil_overshoot_stb_day"], q-target)
            if w["bhp_limited"]:
                controls["producer_bhp"] += 1
            else:
                controls["producer_rate"] += 1
                controls["max_oil_target_residual_stb_day"] = max(
                    controls["max_oil_target_residual_stb_day"], abs(q-target))
        result["well_bhp_psi"] = max(result["well_bhp_psi"], abs(w["bhp"] - c["bhp"]))
        for a, b in zip(w["completions"], c["completions"], strict=True):
            if a["block"] != b["block"] or not all(map(math.isfinite, b["rate"])):
                raise ValueError(f"invalid completion at {name}, day {day}")
            if not inj and min(a["rate"]) < 0:
                reversed_count += 1
            for k, p, q in zip(("completion_oil_stb_day", "completion_water_stb_day",
                                "completion_gas_mscf_day"), a["rate"], b["rate"], strict=True):
                result[k] = max(result[k], abs(p-q))
    return result, reversed_count


def compare(folder, cpu):
    out = dict(sources=_sources(folder, cpu), intervals=0)
    for label in ("matched", "closed"):
        controls = dict(mode_differences_vs_cpu=0, bhp_limit_violations=[],
                        injector_bhp=0, producer_bhp=0, producer_rate=0,
                        max_oil_target_residual_stb_day=0., max_oil_overshoot_stb_day=0.)
        out[label] = dict(controls=controls, reversed_producer_completions=0,
                          max_abs={}, max_abs_through_day880={}, max_abs_days310_360={})
    matched = flow.checked_steps(folder / "matched", True)
    closed = flow.checked_steps(folder / "closed", False)
    with cpu.open() as stream:
        for x, y, z in zip(matched, closed, map(json.loads, stream), strict=True):
            if x["day"] == 0:
                if x["blocks"] != y["blocks"] or z["day"] != 0:
                    raise ValueError("initial state or clock mismatch")
                continue
            out["intervals"] += 1
            for label, step in (("matched", x), ("closed", y)):
                entry = out[label]
                errors, count = _compare(step, z, entry["controls"])
                entry["reversed_producer_completions"] += count
                # A control switch in the disabled-crossflow run breaches a
                # pressure floor on day 890. Keep the full run and a separate
                # comparison through the preceding report date.
                scopes = ["max_abs"]
                if step["day"] <= 880:
                    scopes.append("max_abs_through_day880")
                if 310 <= step["day"] <= 360:
                    scopes.append("max_abs_days310_360")
                for scope in scopes:
                    for k, value in errors.items():
                        entry[scope][k] = max(entry[scope].get(k, 0.), value)
                if step["day"] == 310.:
                    entry["day310_abs"] = errors
                    entry["day310_reversed_producer_completions"] = count
    if out["intervals"] != 93 or out["closed"]["reversed_producer_completions"]:
        raise ValueError("incomplete clock or reverse flow in the closed case")
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=ROOT / "target/spe9")
    parser.add_argument("--cpu", type=Path)
    parser.add_argument("--output", type=Path, default=ROOT / "target/spe9/crossflow.json")
    args = parser.parse_args()
    data = compare(args.folder, args.cpu or args.folder / "cpu.jsonl")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")
    print(args.output)


if __name__ == "__main__":
    main()
