"""One H100 smoke test. Run from Rumbal with modal run bench/native/modal_cuda.py.

Use --darcy-dir target/coupling-check/darcy for a separate source snapshot.
Add --integrated to also compare every paired native case on CPU and CUDA.
Add --vendor with --integrated to send locked crates from the local offline cache.
"""
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess as sp
import tempfile

import modal

app = modal.App("rumbal-darcy-coupling")
# Match ../darcy/bench/blackoil/darcy.py without importing its benchmark app.
image = (
    modal.Image.from_registry("nvidia/cuda:12.8.1-devel-ubuntu24.04", add_python="3.12")
    .apt_install("ca-certificates", "curl", "build-essential")
    .run_commands(
        "curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal --default-toolchain 1.88.0"
    )
    .env({"PATH": "/root/.cargo/bin:/usr/local/cuda/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin"})
)
CASES = """single_oil live_lift finite_support gas_condensate shared_manifold
drift_lift dual_aquifer three_wells restart closed producer_controls waterflood
dual_injection alternating vertical_lift vertical_flood selective_entry""".split()
UNITS = dict(oil=0.158987294928, water=0.158987294928, gas=28.316846592)
LIMITS = dict(pressure_pa=0.1, saturation=1e-8, rs=1e-6, rv=1e-10, bhp_pa=0.1,
              head_pa=0.1, coupling_pa=1e-3, relative_inventory=1e-8,
              relative_rate=1e-6, relative_volume=1e-6, relative_transfer=1e-10,
              field_balance=1e-8, step_balance=1e-8)


def payload(root, darcy, integrated, vendor):
    """Allow source, manifests and the specific synthetic fixtures only."""
    files = {}

    def add(path):
        if path.resolve(strict=True) != path or not path.is_file():
            raise ValueError(f"Expected regular file {path}")
        name = Path("darcy") / path.relative_to(darcy) if path.is_relative_to(darcy) else (
            Path("rumbal") / path.relative_to(root))
        files[name.as_posix()] = path.read_bytes()

    for p in ["build.rs", "tests/coupling.rs", "tests/heads.rs", "tests/crossflow.rs", "tests/coupling.DATA", "tests/small.DATA",
              "tests/water.DATA", "cuda/coupling.cuh", "cuda/crossflow.cuh", "cuda/aggregation.cuh",
              "cuda/blackoil.cu", "cuda/fluid.cuh", "cuda/reduction.cuh", "cuda/solver.cu"]:
        add(darcy / p)
    modules = {darcy: """accelerated amg bin/darcy-cuda bin/darcy-history bin/darcy-init
        blackoil blackoil/coupled blackoil/linear cli corner/connections corner/equil
        corner/equil/pressure corner/equil/tables corner/geometry corner/history corner/input
        corner/mod corner/properties corner/properties/scaling corner/wells corner/wells/schedule
        coupling deck fluid gpu_aggregation gpu_fluid lib linear main model output well well/crossflow""".split()}
    # Newer Darcy trees also compile the METRIC support modules. Keep the
    # allowlist explicit and leave all field data on the caller's machine.
    for module in ("blackoil/linear/metric", "corner/properties/pack"):
        if (darcy / "src" / (module + ".rs")).is_file():
            modules[darcy].append(module)
    for header in ("metric.cuh", "metric_system.cuh"):
        if (darcy / "cuda" / header).is_file():
            add(darcy / "cuda" / header)
    if integrated:
        modules[root] = """gas gathering lib liquid multiphase network oil production/completion
            production/integrated production/matching production/mod tank/connected/aquifer tank/connected/flow
            tank/connected/mod tank/connected/newton tank/mod tank/pvt multiphase/closures surface/mod surface/equipment surface/solve history strict_json optimizer tank/solve tank/well""".split()
        modules[root / "native"] = ["lib", "main", "units"]
    for project, names in modules.items():
        add(project / "Cargo.toml")
        add(project / "Cargo.lock")
        for module in names:
            add(project / "src" / (module + ".rs"))
    if integrated:
        cases = root / "bench/native/cases"
        for suffix in (".json", ".DATA"):
            if {p.stem for p in cases.glob("*" + suffix)} != set(CASES):
                raise ValueError("Review the synthetic case allowlist before running")
            for name in CASES:
                add(cases / (name + suffix))
        if not files.get("rumbal/native/src/main.rs"):
            raise ValueError("Missing native CLI")
    if vendor:
        if not integrated:
            raise ValueError("Use --vendor with --integrated")
        with tempfile.TemporaryDirectory() as temp:
            sp.run(["cargo", "vendor", "--offline", "--locked", "--manifest-path",
                    str(root / "native/Cargo.toml"), temp], cwd=root, check=True, stdout=sp.DEVNULL)
            for path in Path(temp).rglob("*"):
                if path.is_file() and not path.is_symlink():
                    files["rumbal/vendor/" + path.relative_to(temp).as_posix()] = path.read_bytes()
        files["rumbal/.cargo/config.toml"] = (
            b'[source.crates-io]\nreplace-with="vendor"\n[source.vendor]\ndirectory="vendor"\n[net]\noffline=true\n'
        )
    return files


def core():
    tests = sp.run(["cargo", "test", "--release", "--locked", "--features", "cuda", "--test", "coupling",
                    "--test", "heads", "--test", "crossflow"],
                   cwd="darcy", text=True, stdout=sp.PIPE, timeout=160)
    print(tests.stdout, flush=True)
    tests.check_returncode()
    if "test cuda_" not in tests.stdout or "0 ignored" not in tests.stdout:
        raise ValueError("Missing CUDA coupling test")
    summaries = [line for line in tests.stdout.splitlines() if line.startswith("test result:")]
    if len(summaries) != 3 or any("0 failed; 0 ignored" not in line for line in summaries):
        raise ValueError("Missing Darcy test suite")
    return "\n".join(summaries)


def compare(case, cpu, gpu):
    maxima = dict.fromkeys(LIMITS, 0.)
    stats = dict(steps=0, wells=0, completions=0)

    def require(ok, what):
        if not ok:
            raise ValueError(f"{case}, step {stats['steps']}: {what}")

    def measure(key, error):
        require(math.isfinite(error), key)
        maxima[key] = max(maxima[key], abs(error))

    def cells(a, b):
        for x, y in zip(a["blocks"], b["blocks"], strict=True):
            require(x["block"] == y["block"], "block identity")
            for k in ("pressure_pa", "so", "sw", "sg", "rs", "rv"):
                measure("saturation" if k in ("so", "sw", "sg") else k, x[k]-y[k])
        for c, u in UNITS.items():
            total = a["inventory_sm3"][c]
            measure("relative_inventory", (total-b["inventory_sm3"][c])/max(u, total))

    def stream(x, y):
        for c, u in UNITS.items():
            scale = max(u / 86400, x["rate_sm3_s"][c])
            measure("relative_rate", (x["rate_sm3_s"][c]-y["rate_sm3_s"][c])/scale)
            measure("relative_volume", (x["volume_sm3"][c]-y["volume_sm3"][c])/(dt*scale))
            for s in (x, y):
                q = s["rate_sm3_s"][c]
                require(q >= 0, "negative rate")
                measure("relative_transfer", (s["volume_sm3"][c]-dt*q)/(dt*scale))

    cells(cpu["initial"], gpu["initial"])
    previous = [cpu["initial"], gpu["initial"]]
    for a, b in zip(cpu["states"], gpu["states"], strict=True):
        stats["steps"] += 1
        dt = a["dt_s"]
        require(dt > 0 and dt == b["dt_s"] and a["time_s"] == b["time_s"], "clock")
        require(a["wells"].keys() == b["wells"].keys() and a["modes"] == b["modes"], "wells or modes")
        cells(a, b)
        for name, x in a["wells"].items():
            stats["wells"] += 1
            y = b["wells"][name]
            require(x["phase"] == y["phase"] and x["injector"] == y["injector"], name)
            measure("bhp_pa", x["bhp_pa"]-y["bhp_pa"])
            stream(x, y)
            for p, q in zip(x["completions"], y["completions"], strict=True):
                stats["completions"] += 1
                require(p["block"] == q["block"] and p["connection_m3"] == q["connection_m3"], name)
                measure("head_pa", p["head_pa"]-q["head_pa"])
                stream(p, q)
            for w in (x, y):
                for c, u in UNITS.items():
                    total = w["rate_sm3_s"][c]
                    rate = math.fsum(p["rate_sm3_s"][c] for p in w["completions"])
                    measure("relative_transfer", (rate-total)/max(u/86400, total))
        for c, u in UNITS.items():
            for key in ("produced_sm3", "injected_sm3", "exported_sm3"):
                measure("relative_volume", (a[key][c]-b[key][c])/max(u, a[key][c]))
        for report, old, s in zip((cpu, gpu), previous, (a, b)):
            for wid in s["modes"]:
                measure("bhp_pa", a["bhp_pa"][wid]-b["bhp_pa"][wid])
                measure("coupling_pa", s["pressure_residual_pa"][wid])
                measure("coupling_pa", s["bhp_pa"][wid]-s["gathering"]["pressures_pa"][wid]-s["restriction_pa"][wid])
            measure("coupling_pa", s["gathering"]["max_abs_pressure_error_pa"])
            for c, u in UNITS.items():
                init = report["initial"]["inventory_sm3"][c]
                scale = max(u, init+s["injected_sm3"][c])
                prod = max(u, s["produced_sm3"][c])
                ports = s["gathering"]["separator"]
                out = math.fsum(ports[p+"_sm3_s"][c] for p in UNITS)
                for inj, rate, volume in [(True, "injection_sm3_s", "injected_sm3"),
                                          (False, "production_sm3_s", "produced_sm3")]:
                    q = math.fsum(w["rate_sm3_s"][c] for w in s["wells"].values() if w["injector"] == inj)
                    measure("relative_transfer", (s[rate][c]-q)/max(u/86400, q))
                    dv = s[volume][c] - old.get(volume, {}).get(c, 0.)
                    measure("relative_transfer", (dv-dt*q)/max(u, s[volume][c]))
                measure("relative_transfer", (s["exported_sm3"][c]-s["produced_sm3"][c])/prod)
                measure("relative_transfer", s["transfer_error_sm3"][c]/prod)
                measure("relative_transfer", (out-s["production_sm3_s"][c])/max(u/86400, out))
                balance = s["inventory_sm3"][c]-init+s["exported_sm3"][c]-s["injected_sm3"][c]
                delta = s["inventory_sm3"][c]-old["inventory_sm3"][c]+dt*(out-s["injection_sm3_s"][c])
                measure("field_balance", balance/scale)
                measure("field_balance", s["balance_error_sm3"][c]/scale)
                measure("step_balance", delta/scale)
                measure("step_balance", s["step_error_sm3"][c]/scale)
        previous = [a, b]
    require(all(stats.values()), "empty report")
    return dict(stats, maxima=maxima, passed=all(v <= LIMITS[k] for k, v in maxima.items()))


def integrated():
    sp.run(["cargo", "build", "--release", "--locked", "--features", "cuda", "--manifest-path",
            "native/Cargo.toml"], cwd="rumbal", check=True, timeout=135)
    results = {}
    for name in CASES:
        try:
            runs = []
            for backend in ("cpu", "cuda"):
                base = "bench/native/cases/" + name
                cmd = ["target/release/rumbal-darcy", "run", base+".json", base+".DATA", "--backend", backend]
                proc = sp.run(cmd, cwd="rumbal", capture_output=True, text=True, timeout=15)
                if proc.returncode:
                    raise RuntimeError(f"{backend} failed: {proc.stderr[-1200:]}")
                report = json.loads(proc.stdout)
                if (report["kind"], report["schema_version"], report["backend"]) != ("native_production", 1, backend):
                    raise ValueError(f"Unexpected {backend} report")
                runs.append(report)
            results[name] = compare(name, *runs)
        except (ValueError, KeyError, TypeError, RuntimeError, sp.TimeoutExpired) as exc:
            results[name] = dict(passed=False, error=str(exc))
        print(name, results[name], flush=True)
    return results


@app.function(image=image, gpu="H100!", cpu=4, memory=16384, timeout=230, retries=0,
              max_containers=1, scaledown_window=2)
def verify(files: dict[str, bytes], run_integrated: bool):
    gpu = sp.check_output(["nvidia-smi", "--query-gpu=name,driver_version,memory.total",
                           "--format=csv,noheader"], text=True).strip()
    print(gpu, flush=True)
    from contextlib import chdir
    with tempfile.TemporaryDirectory() as tmp, chdir(tmp):
        for name, data in files.items():
            path = Path(name)
            if path.is_absolute() or ".." in path.parts:
                raise ValueError("Invalid source path")
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
        os.environ.update(CUDA_ARCH="sm_90", OMP_NUM_THREADS="1",
                          CARGO_TARGET_DIR=str(Path(tmp) / "rumbal/target"))
        result = dict(gpu=gpu, cuda="12.8.1", rustc=sp.check_output(["rustc", "-V"], text=True).strip(),
                      core=core(), passed=True)
        if run_integrated:
            Path("rumbal/native/vendor").mkdir(exist_ok=True)
            Path("rumbal/native/vendor/darcy").symlink_to(Path(tmp) / "darcy", target_is_directory=True)
            results = integrated()
            result.update(cases=results, limits=LIMITS, unit_floor_sm3=UNITS,
                          passed=all(x["passed"] for x in results.values()))
        return result


@app.local_entrypoint()
def main(integrated: bool = False, vendor: bool = False, darcy_dir: str = "native/vendor/darcy"):
    root = Path(__file__).resolve().parents[2]
    files = payload(root, Path(darcy_dir).resolve(), integrated, vendor)
    print(f"{len(files)} inputs, {sum(map(len, files.values()))} bytes", flush=True)
    report = verify.remote(files, integrated)
    report["input_sha256"] = {k: hashlib.sha256(v).hexdigest() for k, v in sorted(files.items())
                              if not k.startswith("rumbal/vendor/")}
    path = root / "target" / ("native-cuda.json" if integrated else "coupling-cuda.json")
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(path)
    if not report["passed"]:
        raise SystemExit("CPU/CUDA coupling verification failed")
