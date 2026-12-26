"""Run an in-process Darcy/Rumbal forecast in a single native invocation.

Use a trusted FIELD deck path. Darcy resolves its includes on disk. Pass
backend="cuda" explicitly to request the GPU solver. There is no fallback.
"""
import json
import os
from pathlib import Path
import subprocess

from . import RumbalError


def _call(command, case, deck, *, backend, binary):
    if backend not in ("cpu", "cuda"):
        raise ValueError("backend must be cpu or cuda")
    executable = binary or os.environ.get("RUMBAL_DARCY_BIN", "rumbal-darcy")
    proc = subprocess.run(
        [executable, command, "-", deck, "--backend", backend],
        input=json.dumps(case, allow_nan=False), capture_output=True, text=True,
    )
    if proc.returncode:
        try:
            error = json.loads(proc.stderr)["error"]
        except (ValueError, KeyError, TypeError):
            error = proc.stderr.strip() or f"rumbal-darcy exited with {proc.returncode}"
        raise RumbalError(error)
    result = json.loads(proc.stdout)
    if (result.get("kind"), result.get("schema_version"), result.get("backend")) != (
            "native_production", 1, backend):
        raise RumbalError("inconsistent native result or backend")
    return result


def run(case: dict, deck: str | Path, *, backend: str = "cpu",
        binary: str | Path | None = None) -> dict:
    """Return accepted SI steps, per-well and per-completion transfers, and diagnostics."""
    return _call("run", case, deck, backend=backend, binary=binary)


def validate(case: dict, deck: str | Path, *, backend: str = "cpu",
             binary: str | Path | None = None) -> dict:
    """Validate geometry and controls and initialize the selected reservoir solver."""
    return _call("validate", case, deck, backend=backend, binary=binary)
