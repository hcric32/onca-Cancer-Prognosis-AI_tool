"""Run bundled R scripts as isolated subprocesses."""

from __future__ import annotations

import shutil
import subprocess
from collections.abc import Sequence
from importlib.resources import files
from pathlib import Path

from onca.errors import ToolError

STDERR_TAIL = 2000


def r_script(name: str) -> Path:
    return Path(str(files("onca.tools").joinpath("r", name)))


def r_package_installed(package: str, timeout_s: int = 120) -> bool:
    """True when Rscript is on PATH and `package` can be loaded by it."""
    rscript = shutil.which("Rscript")
    if rscript is None:
        return False
    probe = f'quit(status = !requireNamespace("{package}", quietly = TRUE))'
    try:
        proc = subprocess.run(
            [rscript, "--vanilla", "-e", probe],
            capture_output=True,
            text=True,
            timeout=timeout_s,
            check=False,
        )
    except (subprocess.TimeoutExpired, OSError):
        return False
    return proc.returncode == 0


def run_rscript(script: Path, args: Sequence[str], timeout_s: int = 1800) -> None:
    rscript = shutil.which("Rscript")
    if rscript is None:
        raise ToolError(
            "R is not available. Run Onca inside its environment (`pixi run onca ...`)."
        )
    try:
        proc = subprocess.run(
            [rscript, "--vanilla", str(script), *args],
            capture_output=True,
            text=True,
            timeout=timeout_s,
            check=False,
        )
    except subprocess.TimeoutExpired as exc:
        raise ToolError(f"R analysis timed out after {timeout_s} seconds.") from exc
    if proc.returncode != 0:
        raise ToolError(f"R analysis failed: {proc.stderr[-STDERR_TAIL:].strip()}")
