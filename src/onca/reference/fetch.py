"""Download reference data with checksum verification."""

from __future__ import annotations

import hashlib
import tarfile
from pathlib import Path

import httpx

from onca.reference.sources import ASCAT_TCGA_HG19, PANCANATLAS, Source

CHUNK = 1 << 20


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def download(source: Source, dest_dir: Path, client: httpx.Client) -> Path:
    dest_dir.mkdir(parents=True, exist_ok=True)
    target = dest_dir / source.filename
    if target.exists() and _sha256(target) == source.sha256:
        return target
    partial = target.with_suffix(target.suffix + ".part")
    with client.stream("GET", source.url, follow_redirects=True, timeout=120) as resp:
        resp.raise_for_status()
        with partial.open("wb") as fh:
            for chunk in resp.iter_bytes(CHUNK):
                fh.write(chunk)
    actual = _sha256(partial)
    if actual != source.sha256:
        partial.unlink()
        raise ValueError(
            f"{source.filename}: checksum mismatch (expected {source.sha256}, got {actual}). "
            "The upstream file changed; review it before updating the pinned checksum."
        )
    partial.replace(target)
    return target


def fetch_ascat(dest_dir: Path, client: httpx.Client | None = None) -> Path:
    own = client is None
    http = client or httpx.Client()
    try:
        paths = {s.key: download(s, dest_dir, http) for s in ASCAT_TCGA_HG19}
    finally:
        if own:
            http.close()
    if not (dest_dir / "segments").is_dir():
        with tarfile.open(paths["segments"]) as tar:
            tar.extractall(dest_dir, filter="data")
    return dest_dir


def fetch_pancanatlas(dest_dir: Path, client: httpx.Client | None = None) -> Path:
    own = client is None
    http = client or httpx.Client()
    try:
        for s in PANCANATLAS:
            download(s, dest_dir, http)
    finally:
        if own:
            http.close()
    return dest_dir
