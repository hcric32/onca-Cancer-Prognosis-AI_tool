"""Download reference data with checksum verification."""

from __future__ import annotations

import hashlib
import tarfile
from pathlib import Path

import httpx

from onca.atomic import write_directory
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


SEGMENTS = "segments"


def _segment_name(member: tarfile.TarInfo) -> str | None:
    """The member's path inside `segments/`, or None for anything else (and the folder itself)."""
    folder, _, name = member.name.partition("/")
    return name if folder == SEGMENTS and name else None


def _unpack_segments(archive: Path, final: Path) -> None:
    """Make `final` hold every file of the release, unpacking only when one is missing or has
    another size (a stopped unpacking, or a new release). The folder is replaced in one step."""

    def only_segments(member: tarfile.TarInfo, dest: str) -> tarfile.TarInfo | None:
        name = _segment_name(member)
        return tarfile.data_filter(member.replace(name=name), dest) if name else None

    with tarfile.open(archive) as tar:
        expected = {n: m.size for m in tar if m.isfile() and (n := _segment_name(m))}
        present = {p.name: p.stat().st_size for p in final.iterdir()} if final.is_dir() else {}
        if all(present.get(n) == size for n, size in expected.items()) and expected:
            return
        write_directory(final, lambda tmp: tar.extractall(tmp, filter=only_segments))


def fetch_ascat(dest_dir: Path, client: httpx.Client | None = None) -> Path:
    own = client is None
    http = client or httpx.Client()
    try:
        paths = {s.key: download(s, dest_dir, http) for s in ASCAT_TCGA_HG19}
    finally:
        if own:
            http.close()
    _unpack_segments(paths["segments"], dest_dir / SEGMENTS)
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
