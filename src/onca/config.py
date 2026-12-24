"""Where Onca keeps data. Always outside the repository and cloud-synced folders."""

from __future__ import annotations

import os
import tomllib
from pathlib import Path

# Text in a path that means a synced folder, and the service named in the warning.
_SYNCED_MARKERS = {
    "onedrive": "onedrive",
    "dropbox": "dropbox",
    "google drive": "google drive",
    "googledrive-": "google drive",
    "icloud": "icloud",
    "com~apple~clouddocs": "icloud",
}
# Whole folder names of a Google Drive mount (too common as words to match inside a name).
_SYNCED_FOLDERS = {"my drive": "google drive", "shared drives": "google drive"}
_PROJECT_NAME = "onca"

# Approximate prices, US$ per million tokens (input, output). Shown only as "approximate".
MODEL_PRICES_USD_PER_MTOK: dict[str, tuple[float, float]] = {"claude-opus-5-5": (4.0, 20.0)}


def data_dir() -> Path:
    return Path(os.environ.get("ONCA_DATA_DIR", str(Path.home() / "onca-data"))).expanduser()


# Folders of the data directory that hold tumour data (the reference cohort is public data).
_PRIVATE = frozenset({"analyses", "comparisons", "chat", "ui"})


def private_dir(path: Path, *, exist_ok: bool = False) -> None:
    """Make a folder and its missing parents. Those that will hold tumour data in the data
    directory are readable by this account only, also when one of its folders is a link to another
    disk; existing folders, and other places, keep the usual permissions."""
    base = data_dir().resolve()
    target = path.resolve()
    roots = [(base / name).resolve() for name in sorted(_PRIVATE)]
    root = next((r for r in roots if target.is_relative_to(r)), None)
    if root is None:
        path.mkdir(parents=True, exist_ok=exist_ok)
        return
    root.parent.mkdir(parents=True, exist_ok=True)
    for parent in reversed(target.parents):
        if parent.is_relative_to(root):
            parent.mkdir(mode=0o700, exist_ok=True)
    target.mkdir(mode=0o700, exist_ok=exist_ok)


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


def _synced_services(path: Path) -> list[str]:
    """The cloud services whose folder holds `path`, as given or once resolved (so a relative
    path or a link into a synced folder counts)."""
    found: list[str] = []
    for p in (path, path.expanduser().resolve()):
        lowered = str(p).lower()
        found += [s for marker, s in _SYNCED_MARKERS.items() if marker in lowered]
        found += [s for part in p.parts if (s := _SYNCED_FOLDERS.get(part.lower())) is not None]
    return list(dict.fromkeys(found))


def location_warnings(path: Path) -> list[str]:
    """Plain-language warnings for a place genomic data or results would be read or written.

    Flags cloud-synced folders (data would be uploaded) and the Onca source repository
    (data could be committed by mistake). Warnings only; callers do not refuse.
    """
    warnings = [
        f"{path} appears to be inside a cloud-synced folder ({m}); genomic data there would "
        "be uploaded to that cloud service. Use a local folder instead (for the data "
        "directory, set ONCA_DATA_DIR to a local path)."
        for m in _synced_services(path)
    ]
    if (root := onca_repository_root(path)) is not None:
        warnings.append(
            f"{path} is inside the Onca source repository ({root}); genomic data or results "
            "there could be committed by mistake. Use a folder outside the repository."
        )
    return warnings


def data_dir_warnings(path: Path) -> list[str]:
    return location_warnings(path)
