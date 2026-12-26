"""Collect Flow 2024.10 SPE9 output. No local application data is uploaded."""
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import time
import zlib

import modal

app = modal.App("spe9-matched-flow")
image = modal.Image.from_dockerfile("native/vendor/darcy/bench/flow/Dockerfile")
HASHES = {
    "SPE9.DATA": "fb0ff9c203b2ecdb87e75a23cb574e47eaf6576aee2a5c0730f05b13ec39f709",
    "PERMVALUES.DATA": "355dfe63d2ee7bd8f420701319a1dc55ff4a9c472700687dfb0551fa3b77e381",
    "TOPSVALUES.DATA": "a6f4b0a7075f22a0790f37f5e921500d682581c3ef91bf5484ca81833108d50d",
}


def sources():
    files = {}
    for name, digest in HASHES.items():
        data = (Path("../darcy/.data/spe9") / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError("Unexpected SPE9 input " + name)
        files[name] = data
    return files


def instrument(deck, replay):
    # Add output requests only, without changing controls or timestep settings.
    extra = """RPTSOL
 'RESTART=2' /
SUMMARY
FOIP
FWIP
FGIP
FOPT
FWPT
FGPT
FWIT
FWIR
FPR
COPR
/
CWPR
/
CGPR
/
CWIR
/
"""
    if replay:
        # Make every accepted interval a report interval, retaining all events.
        import sys
        sys.path.insert(0, "../darcy/bench/flow")
        from run import arrays
        base = Path("target/spe9/baseline/SPE9")
        index = dict(arrays(base.with_suffix(".SMSPEC")))["KEYWORDS"].index("TIME")
        days = [row[index] for k, row in arrays(base.with_suffix(".UNSMRY")) if k == "PARAMS"]
        if days != sorted([1, 4, 375, *range(10, 901, 10)]):
            raise ValueError("Unexpected reference clock")
        for start, end in [(0, 300), (300, 360), (360, 900)]:
            times = [start] + [int(d) for d in days if start < d <= end]
            values = " ".join(str(b-a) for a, b in zip(times, times[1:]))
            old = f"TSTEP\n{(end-start)//10}*10 /".encode()
            if deck.count(old) != 1:
                raise ValueError("Unexpected TSTEP")
            deck = deck.replace(old, f"TSTEP\n{values} /".encode())
        extra = extra.replace("SUMMARY", "RPTRST\n 'BASIC=2' 'FIP' /\nSUMMARY")
        deck = deck.replace(b"'BASIC=2' /", b"'BASIC=2' 'FIP' /")
    return deck.replace(b"\nSUMMARY\n", b"\n" + extra.encode(), 1)


@app.function(image=image, cpu=(1, 1), memory=4096, timeout=125, retries=0,
              max_containers=1, scaledown_window=2)
def compute(files, opts):
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, data in files.items():
            (folder / name).write_bytes(data)
        help_text = subprocess.run(["flow", "--help-all"], cwd=folder,
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT).stdout
        version = subprocess.check_output(["flow", "--version"], text=True).strip()
        print(version, flush=True)
        cmd = ["flow", "SPE9.DATA", "--threads-per-process=1", *opts]
        t = time.monotonic()
        proc = subprocess.run(cmd, cwd=tmp, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=110)
        meta = dict(version=version, command=cmd, elapsed_s=time.monotonic()-t, exit=proc.returncode)
        print(meta, flush=True)
        out = {"help.txt": help_text, "flow.log": proc.stdout}
        for ext in ("UNRST", "SMSPEC", "UNSMRY", "PRT", "DBG"):
            path = folder / ("SPE9." + ext)
            if path.exists():
                out[path.name] = path.read_bytes()
        return meta, {k: zlib.compress(v, 2) for k, v in out.items()}


@app.local_entrypoint()
def main(label: str = "baseline"):
    if label not in ("baseline", "matched", "tight", "closed"):
        raise ValueError("expected baseline, matched, tight or closed")
    options = ""
    files = sources()
    replay = label != "baseline"
    files["SPE9.DATA"] = instrument(files["SPE9.DATA"], replay)
    if replay:
        options += " --enable-adaptive-time-stepping=false --enable-opm-rst-file=true --ecl-output-double-precision=true"
    if label == "tight":
        options += (" --tolerance-cnv=1e-7 --tolerance-cnv-relaxed=1e-7"
                    " --tolerance-mb=1e-9 --tolerance-mb-relaxed=1e-9"
                    " --tolerance-wells=1e-6 --relaxed-well-flow-tol=1e-6"
                    " --shut-unsolvable-wells=false --max-inner-iter-wells=150"
                    " --newton-max-iterations=35 --linear-solver-reduction=1e-4")
    if label == "closed":
        # Diagnostic variant only. WELSPECS item 10 disallows crossflow.
        import re
        deck, n = re.subn(rb"(?m)^([ \t]*'PRODU\d+'[ \t]+.*?\b60)[ \t]*/",
                          rb"\1 2* 'NO' /", files["SPE9.DATA"])
        if n != 25:
            raise ValueError("expected exactly 25 producers")
        files["SPE9.DATA"] = deck
    dest = Path("target/spe9") / label
    dest.mkdir(parents=True, exist_ok=True)
    meta, output = compute.remote(files, options.split())
    meta["inputs"] = HASHES
    output["SPE9.DATA"] = zlib.compress(files["SPE9.DATA"])
    meta["output"] = {}
    for key, data in output.items():
        raw = zlib.decompress(data)
        (dest/key).write_bytes(raw)
        meta["output"][key] = hashlib.sha256(raw).hexdigest()
    (dest/"meta.json").write_text(json.dumps(meta, indent=2)+"\n")
    print(dest, meta["exit"])
    if meta["exit"]:
        print((dest/"flow.log").read_text()[-1700:])
        raise SystemExit(1)
