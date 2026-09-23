"""Where Onca keeps data. Always outside the repository and cloud-synced folders."""

from __future__ import annotations

import os
from pathlib import Path

_SYNCED_MARKERS = ("onedrive", "dropbox", "google drive", "icloud")


def data_dir() -> Path:
    return Path(os.environ.get("ONCA_DATA_DIR", str(Path.home() / "onca-data"))).expanduser()


def data_dir_warnings(path: Path) -> list[str]:
    lowered = str(path).lower()
    return [
        f"The data directory {path} appears to be inside a cloud-synced folder ({m}); genomic "
        "data there would be uploaded to that cloud service. Set ONCA_DATA_DIR to a local path."
        for m in _SYNCED_MARKERS
        if m in lowered
    ]
