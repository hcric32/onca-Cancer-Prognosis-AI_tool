"""Run PyClone-VI as an isolated subprocess (the clone-test settings)."""

from __future__ import annotations

import re
import shutil
import subprocess
import tempfile
from functools import cache
from pathlib import Path

import pandas as pd

from onca.errors import ToolError
from onca.subclonal.convert import PYCLONE_COLUMNS

SEED = 20261209
MAX_CLUSTERS = 10
RESTARTS = 10
STDERR_TAIL = 200


class PycloneMissing(ToolError):
    """PyClone-VI is not on PATH."""


def pyclone_available() -> bool:
    return shutil.which("pyclone-vi") is not None


@cache
def _version(exe: str) -> str | None:
    try:
        proc = subprocess.run([exe, "--version"], capture_output=True, text=True, timeout=60)
    except (subprocess.TimeoutExpired, OSError):
        return None
    m = re.search(r"(\d+(?:\.\d+)+\S*)", proc.stdout + proc.stderr)
    return m.group(1) if proc.returncode == 0 and m else None


def pyclone_version() -> str | None:
    exe = shutil.which("pyclone-vi")
    return None if exe is None else _version(exe)


def _short(text: str) -> str:
    lines = [ln.strip() for ln in text.strip().splitlines() if ln.strip()]
    return (lines[-1] if lines else "no message")[-STDERR_TAIL:]


def run_pyclone(table: pd.DataFrame, seed: int = SEED, timeout_s: int = 1800) -> pd.DataFrame:
    """Fit the table with PyClone-VI and return its results table.

    Raises ToolError (PycloneMissing when it is not installed) on failure or timeout."""
    exe = shutil.which("pyclone-vi")
    if exe is None:
        raise PycloneMissing("PyClone-VI is not installed.")
    with tempfile.TemporaryDirectory() as td:
        inp, h5, out = Path(td) / "in.tsv", Path(td) / "fit.h5", Path(td) / "out.tsv"
        table[PYCLONE_COLUMNS].to_csv(inp, sep="\t", index=False)
        steps = [
            [
                exe, "fit", "-i", str(inp), "-o", str(h5), "-c", str(MAX_CLUSTERS),
                "-d", "beta-binomial", "-r", str(RESTARTS), "--seed", str(seed),
            ],
            [exe, "write-results-file", "-i", str(h5), "-o", str(out)],
        ]  # fmt: skip
        for cmd in steps:
            try:
                proc = subprocess.run(
                    cmd, capture_output=True, text=True, timeout=timeout_s, check=False
                )
            except subprocess.TimeoutExpired as exc:
                raise ToolError(f"timed out after {timeout_s} seconds") from exc
            except OSError as exc:
                raise ToolError(str(exc)) from exc
            if proc.returncode != 0:
                raise ToolError(_short(proc.stderr or proc.stdout))
        try:
            return pd.read_csv(out, sep="\t")
        except (OSError, pd.errors.ParserError, pd.errors.EmptyDataError) as exc:
            raise ToolError(f"no results were written ({exc})") from exc
