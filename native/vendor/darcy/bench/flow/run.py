"""Benchmark Flow and optionally Darcy with fresh processes. Linux, Python 3.10+."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import statistics
import struct
import subprocess
import tempfile
import time


def read_record(stream):
    """Read one big-endian, Fortran unformatted record."""
    prefix = stream.read(4)
    if not prefix:
        return None
    (size,) = struct.unpack(">I", prefix)
    data = stream.read(size)
    if size != len(data) or stream.read(4) != prefix:
        raise ValueError("Truncated or inconsistent Eclipse binary record")
    return data


def arrays(path):
    with path.open("rb") as stream:
        while (header := read_record(stream)) is not None:
            key, count, kind = struct.unpack(">8si4s", header)
            kind = kind.decode("ascii")
            char = kind.startswith("C")
            if char:
                size = 8 if kind == "CHAR" else int(kind[1:])
            else:
                code = {"REAL": "f", "INTE": "i", "LOGI": "i", "DOUB": "d", "MESS": "b"}[kind]
                size = struct.calcsize(">" + code)
            data = bytearray()
            while len(data) < size * count:
                chunk = read_record(stream)
                if not chunk:
                    raise ValueError(f"Missing payload in {path} for {key}")
                data.extend(chunk)
            if char:
                values = [x.decode("ascii").strip() for (x,) in struct.iter_unpack(f">{size}s", data)]
            else:
                values = struct.unpack(f">{count}{code}", data)
            yield key.decode("ascii").strip(), values


def reports(path):
    """Select the last numerical substep of every Eclipse report step."""
    last = None
    for name, data in arrays(path):
        if name == "SEQHDR" and last is not None:
            yield last
            last = None
        elif name == "PARAMS":
            last = data
    if last is not None:
        yield last


def history(base):
    spec = dict(arrays(base.with_suffix(".SMSPEC")))
    names = spec.get("WGNAMES", spec.get("NAMES"))
    keys = []
    for key, name, num in zip(spec["KEYWORDS"], names, spec["NUMS"], strict=True):
        if key.startswith("W"):
            key += "_" + name
        elif key.startswith("B"):
            key += f"_{num}"
        keys.append(key)
    for data in reports(base.with_suffix(".UNSMRY")):
        raw = dict(zip(keys, data, strict=True))
        # Use the field vector if requested. SPE1 and SPE9 also write well vectors.
        row = {"day": raw["TIME"]}
        for key in ("FOPR", "FGPR", "FWPR", "FGIR", "FWIR", "FOPT", "FGPT", "FWPT", "FGIT", "FWIT"):
            if key in raw:
                row[key] = raw[key]
            else:
                values = [v for k, v in raw.items() if k.startswith("W" + key[1:] + "_")]
                if values:
                    row[key] = sum(values)
        if "FGPR" not in row and "FGOR" in raw:
            row["FGPR"] = row["FOPR"] * raw["FGOR"]
        if "FPR" in raw:
            row["FPR"] = raw["FPR"]
        for key, value in raw.items():
            if key.startswith(("WBHP_", "BPR_", "BGSAT_", "BWSAT_", "BOSAT_", "BRS_",
                               "WGPR_", "WOPR_", "WWPR_", "WGIR_", "WOIR_", "WWIR_")):
                row[key] = value
        yield row


def export(base, destination):
    rows = list(history(base))
    if not rows or rows[0]["day"] <= 0 or any(a["day"] >= b["day"] for a, b in zip(rows, rows[1:])):
        raise ValueError(f"Invalid output timeline for {base}")
    with destination.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows({k: format(v, ".9g") for k, v in row.items()} for row in rows)
    print(f"{destination}: {len(rows)} reports, day {rows[-1]['day']}")


def run(command):
    """Collect process wall time, CPU usage, peak RSS, and solver counters."""
    with tempfile.TemporaryDirectory() as tmp:
        output = Path(tmp, "usage")
        t = time.perf_counter()
        proc = subprocess.run(
            ["/usr/bin/time", "-o", str(output), "-f", "%U %S %M", *map(str, command)],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace",
        )
        elapsed = time.perf_counter() - t
        if proc.returncode:
            raise RuntimeError(f"{command} exited {proc.returncode}\n{proc.stdout[-3000:]}")
        usr, sys, rss = output.read_text().split()
        stats = dict(wall_s=round(elapsed, 6), user_s=float(usr), kernel_s=float(sys), peak_rss_kib=int(rss))
        if command[0] == "flow":
            for key, label in [
                ("threads", "Threads per MPI process"),
                ("steps", "Number of timesteps"),
                ("newton", "Overall Newton Iterations"),
                ("linear", "Overall Linear Iterations"),
                ("simulation_s", "Simulation time"),
                ("io_s", "Output write time"),
                ("assembly_s", "Assembly time"),
                ("linear_s", "Linear solve time"),
            ]:
                match = re.search(rf"{label}:\s+([0-9.]+)", proc.stdout)
                if not match:
                    raise ValueError(f"Missing {label} in {proc.stdout[-1000:]}")
                stats[key] = float(match[1]) if key.endswith("_s") else int(match[1])
            if stats["threads"] != 1:
                raise ValueError("Expected a single thread")
        else:
            report = json.loads(proc.stdout.strip().splitlines()[-1])
            stats.update(
                threads=1, steps=report["accepted_steps"], newton=report["newton_iterations"],
                linear=report["linear_iterations"], simulation_s=report["solver_s"], darcy=report,
            )
        return stats


def rust_build(directory):
    library = Path(directory, "libdarcy.rlib")
    executable = Path(directory, "darcy")
    rc = ["rustc", "--edition=2021", "-C", "opt-level=3", "-C", "target-cpu=native", "-C", "codegen-units=1"]
    subprocess.run(rc + ["--crate-name", "darcy", "--crate-type", "lib", "src/lib.rs", "-o", library], check=True)
    subprocess.run(rc + ["-C", "lto=thin", "--extern", f"darcy={library}",
                         "src/main.rs", "-o", executable], check=True)
    return executable


def benchmark(deck, repeats, compare):
    processor = Path("/proc/cpuinfo").read_text().split("\n\n", 1)[0]
    info = {k.strip(): v.strip() for line in processor.splitlines() if ":" in line
            for k, v in [line.split(":", 1)]}
    cpu = info.get("model name", "unknown")
    if cpu == "unknown" and "vendor_id" in info:
        # gVisor can expose family and model numbers without a marketing name.
        cpu = f"{info['vendor_id']} family {info.get('cpu family', '?')} model {info.get('model', '?')}"
    machine = dict(cpu=cpu, arch=platform.machine(), deck=deck.name,
                   deck_sha256=hashlib.sha256(deck.read_bytes()).hexdigest())
    flow = Path("results/flow")
    darcy = Path("results/darcy-flow")
    results = {flow: dict(machine, version=subprocess.check_output(["flow", "--version"], text=True).strip(), runs=[])}
    if compare:
        targets = subprocess.check_output(["rustc", "--print", "target-cpus"], text=True)
        native = next((s.strip() for s in targets.splitlines() if s.strip().startswith("native ")), None)
        version = subprocess.check_output(["rustc", "--version"], text=True).strip()
        results[darcy] = dict(machine, version=version, native_target=native, runs=[])
    for directory, metrics in results.items():
        directory.mkdir(parents=True, exist_ok=True)
        dest = directory / (deck.stem + ".csv")
        if directory == flow:
            with tempfile.TemporaryDirectory() as tmp:
                metrics["with_output"] = run(["flow", deck, "--output-dir=" + tmp])
                export(Path(tmp, deck.stem), dest)
        else:
            metrics["with_output"] = run([compare, deck, "--output", dest])
    for i in range(repeats):
        # Alternate the order of launches to reduce bias due to warm-up.
        for directory in list(results)[::(-1 if i % 2 else 1)]:
            if directory == flow:
                with tempfile.TemporaryDirectory() as tmp:
                    trial = run(["flow", deck, "--output-dir=" + tmp, "--output-mode=none", "--enable-ecl-output=false"])
                    if any(Path(tmp).glob("*.UN*")):
                        raise RuntimeError("Flow wrote binary output during a no-output trial")
            else:
                trial = run([compare, deck, "--no-output"])
            results[directory]["runs"].append(trial)
            print(f"{deck.stem} {directory} {trial['wall_s']:.3f} s {trial['peak_rss_kib']} KiB")
    for directory, metrics in results.items():
        for field in ("wall_s", "peak_rss_kib"):
            metrics["median_" + field] = statistics.median(x[field] for x in metrics["runs"])
        (directory / (deck.stem + ".json")).write_text(json.dumps(metrics, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--compare", action="store_true", help="Build and time Darcy alongside Flow")
    parser.add_argument("decks", nargs="+", type=Path)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("repeats must be positive")
    os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    with tempfile.TemporaryDirectory() as build:
        executable = rust_build(build) if args.compare else None
        for deck in args.decks:
            benchmark(deck, args.repeats, executable)
