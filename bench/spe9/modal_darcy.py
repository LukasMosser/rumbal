"""One paired SPE9 CPU and CUDA verification, using identical Rust binaries."""
import hashlib
import json
import os
from pathlib import Path
import runpy
import subprocess as sp
import tempfile
import zlib

import modal

app = modal.App("spe9-matched-darcy")
image = (
    modal.Image.from_registry("nvidia/cuda:12.8.1-devel-ubuntu24.04", add_python="3.12")
    .apt_install("ca-certificates", "curl", "build-essential")
    .run_commands(
        "curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal --default-toolchain 1.88.0"
    )
    .env({"PATH": "/root/.cargo/bin:/usr/local/cuda/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin"})
)


def payload(darcy):
    # Reuse the native test's allowlist, filtering out all other fixtures.
    root = Path.cwd()
    native = runpy.run_path("bench/native/modal_cuda.py")
    files = {k: v for k, v in native["payload"](root, darcy, True, False).items()
             if not k.startswith(("rumbal/bench/", "darcy/tests/"))}
    driver = "native/examples/spe9_steps.rs"
    files["rumbal/" + driver] = (root / driver).read_bytes()
    files.update(runpy.run_path("bench/spe9/modal_flow.py")["sources"]())
    steps = Path("bench/spe9/dt.txt").read_bytes()
    if list(map(float, steps.split())) != [1, 3, 6] + [10]*36 + [5, 5] + [10]*52:
        raise ValueError("Unexpected Flow clock")
    files["dt.txt"] = steps
    return files


@app.function(image=image, gpu="H100!", cpu=4, memory=16384, timeout=235, retries=0,
              max_containers=1, scaledown_window=2)
def run(files, producer_crossflow):
    gpu = sp.check_output(["nvidia-smi", "--query-gpu=name,driver_version,memory.total",
                           "--format=csv,noheader"], text=True).strip()
    print(gpu, flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for name, data in files.items():
            if Path(name).is_absolute() or ".." in Path(name).parts:
                raise ValueError("invalid input path")
            path = root / name
            path.parent.mkdir(exist_ok=True, parents=True)
            path.write_bytes(data)
        (root/"rumbal/native/vendor").mkdir(exist_ok=True)
        (root/"rumbal/native/vendor/darcy").symlink_to(root/"darcy", target_is_directory=True)
        os.environ.update(CUDA_ARCH="sm_90", CARGO_TARGET_DIR=str(root/"target"))
        sp.run(["cargo", "build", "--release", "--locked", "--features", "cuda",
                "--manifest-path", "rumbal/native/Cargo.toml", "--example", "spe9_steps"],
               cwd=tmp, check=True, timeout=175)
        meta = dict(gpu=gpu, cuda="12.8.1", rustc=sp.check_output(["rustc", "-V"], text=True).strip())
        meta["producer_crossflow"] = producer_crossflow
        flags = ["--producer-crossflow"] if producer_crossflow else []
        results = {}
        for backend in ("cpu", "cuda"):
            data = sp.check_output(["target/release/examples/spe9_steps", "--backend", backend,
                                    "--steps", "dt.txt", "SPE9.DATA", *flags], cwd=tmp, timeout=42)
            if data.count(b"\n") != 94 or json.loads(data.rstrip().rsplit(b"\n", 1)[1])["day"] != 900.:
                raise ValueError("incomplete trajectory")
            print(backend, "93 accepted intervals through day 900", flush=True)
            results[backend] = zlib.compress(data, 1)
        return meta, results


@app.local_entrypoint()
def main(darcy_dir: str = "native/vendor/darcy", dry_run: bool = False, producer_crossflow: bool = False):
    files = payload(Path(darcy_dir).resolve())
    if dry_run:
        print(*files, sep="\n")
        return
    meta, results = run.remote(files, producer_crossflow)
    folder = Path("target/spe9-crossflow" if producer_crossflow else "target/spe9")
    folder.mkdir(parents=True, exist_ok=True)
    meta["inputs"] = {k: hashlib.sha256(v).hexdigest() for k, v in sorted(files.items())}
    meta["outputs"] = {}
    for backend, compressed in results.items():
        raw = zlib.decompress(compressed)
        (folder / (backend + ".jsonl")).write_bytes(raw)
        meta["outputs"][backend] = hashlib.sha256(raw).hexdigest()
    (folder/"hardware.json").write_text(json.dumps(meta, indent=2)+"\n")
    print(folder, meta["gpu"])
