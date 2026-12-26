"""Script the Rumbal CLI using ordinary dictionaries. Requires Python 3.10+."""
import json
import os
from pathlib import Path
import subprocess

__all__ = ["run", "validate", "RumbalError"]


class RumbalError(ValueError):
    """The engine rejected the case or could not solve it."""


def _call(command: str, case: dict, binary: str | Path | None) -> dict:
    executable = binary or os.environ.get("RUMBAL_BIN", "rumbal")
    result = subprocess.run(
        [executable, command, "-"],
        input=json.dumps(case, allow_nan=False),
        text=True,
        capture_output=True,
        check=False,
    )
    if result.returncode:
        try:
            message = json.loads(result.stderr)["error"]
        except (ValueError, KeyError, TypeError):
            message = result.stderr.strip() or f"rumbal exited with {result.returncode}"
        raise RumbalError(message)
    report = json.loads(result.stdout)
    if report.get("schema_version") != 1:
        raise RumbalError("unsupported result schema")
    return report


def run(case: dict, *, binary: str | Path | None = None) -> dict:
    """Validate, solve, and return a versioned report. Never mutates case."""
    return _call("run", case, binary)


def validate(case: dict, *, binary: str | Path | None = None) -> dict:
    """Check declarations and inputs. Does not guarantee convergence."""
    return _call("validate", case, binary)
