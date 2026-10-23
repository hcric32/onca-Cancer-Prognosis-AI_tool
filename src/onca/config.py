"""Where Onca keeps data. Always outside the repository and cloud-synced folders."""

from __future__ import annotations

import os
import tomllib
from pathlib import Path

_SYNCED_MARKERS = ("onedrive", "dropbox", "google drive", "icloud")
_PROJECT_NAME = "onca"

# Approximate prices, US$ per million tokens (input, output). Shown only as "approximate".
MODEL_PRICES_USD_PER_MTOK: dict[str, tuple[float, float]] = {"claude-opus-5-5": (4.0, 20.0)}


def data_dir() -> Path:
    return Path(os.environ.get("ONCA_DATA_DIR", str(Path.home() / "onca-data"))).expanduser()


def approx_usd(model: str, tokens_in: int, tokens_out: int) -> float | None:
    """Approximate cost in US$ from the price table; None for a model not in it."""
    price = MODEL_PRICES_USD_PER_MTOK.get(model)
    if price is None:
        return None
    return (tokens_in * price[0] + tokens_out * price[1]) / 1_000_000


def onca_repository_root(path: Path) -> Path | None:
    """The Onca source checkout containing `path` (which need not exist yet), if any."""
    resolved = path.expanduser().resolve()
    for candidate in (resolved, *resolved.parents):
        pyproject = candidate / "pyproject.toml"
        if not pyproject.is_file():
            continue
        try:
            project = tomllib.loads(pyproject.read_text()).get("project", {})
        except (OSError, UnicodeDecodeError, tomllib.TOMLDecodeError):
            continue
        if isinstance(project, dict) and project.get("name") == _PROJECT_NAME:
            return candidate
    return None


def location_warnings(path: Path) -> list[str]:
    """Plain-language warnings for a place genomic data or results would be read or written.

    Flags cloud-synced folders (data would be uploaded) and the Onca source repository
    (data could be committed by mistake). Warnings only; callers do not refuse.
    """
    lowered = str(path).lower()
    warnings = [
        f"{path} appears to be inside a cloud-synced folder ({m}); genomic data there would "
        "be uploaded to that cloud service. Use a local folder instead (for the data "
        "directory, set ONCA_DATA_DIR to a local path)."
        for m in _SYNCED_MARKERS
        if m in lowered
    ]
    if (root := onca_repository_root(path)) is not None:
        warnings.append(
            f"{path} is inside the Onca source repository ({root}); genomic data or results "
            "there could be committed by mistake. Use a folder outside the repository."
        )
    return warnings


def data_dir_warnings(path: Path) -> list[str]:
    return location_warnings(path)
