"""Download the open MC3 public MAF (TCGA PanCanAtlas, Ellrott et al. 2018) from the GDC.

File: mc3.v0.2.8.PUBLIC.maf.gz, GDC file id 1c8cfe5f-e52d-41ba-94da-f15ea1337efc (listed on
https://gdc.cancer.gov/about-data/publications/mc3-2017). The file is open access: no token is sent.
The script first asks the GDC for the first bytes with no credentials; if the GDC answers anything
other than success (for example 401/403, a controlled file) it stops and says so. Saved to
ONCA_DATA_DIR/validation/mc3/ with its sha256 and size in mc3_manifest.json. The transfer resumes
after a dropped connection (HTTP Range), like scripts/validation/pcawg_gate.py.
"""

from __future__ import annotations

import hashlib
import json
import sys
from collections.abc import Sequence
from pathlib import Path

import httpx

from onca.config import data_dir

FILE_ID = "1c8cfe5f-e52d-41ba-94da-f15ea1337efc"
FILE_NAME = "mc3.v0.2.8.PUBLIC.maf.gz"
URL = f"https://api.gdc.cancer.gov/data/{FILE_ID}"
GZIP_MAGIC = b"\x1f\x8b"


class FetchError(Exception):
    """The MC3 file is not open, or could not be downloaded."""


def mc3_dir() -> Path:
    return data_dir() / "validation" / "mc3"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def check_open(client: httpx.Client) -> int:
    """Total size in bytes, raising FetchError unless the GDC serves the file without a token."""
    resp = client.get(URL, headers={"Range": "bytes=0-1023"})
    if resp.status_code not in (200, 206):
        raise FetchError(
            f"The GDC did not serve {FILE_NAME} without a token (HTTP {resp.status_code}); "
            "it is not an open file, so it is not downloaded."
        )
    if not resp.content.startswith(GZIP_MAGIC):
        raise FetchError("The GDC answer is not a gzip file; refusing to download.")
    total = resp.headers.get("content-range", "").rpartition("/")[2]
    return int(total) if total.isdigit() else int(resp.headers.get("content-length", 0))


def download(client: httpx.Client, dest: Path, size: int, attempts: int = 60) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    for attempt in range(1, attempts + 1):
        have = part.stat().st_size if part.exists() else 0
        if size and have == size:
            part.replace(dest)
            return
        headers = {"Range": f"bytes={have}-"} if have else {}
        try:
            with client.stream("GET", URL, headers=headers) as resp:
                if resp.status_code == 416:
                    part.replace(dest)
                    return
                if resp.status_code not in (200, 206):
                    raise FetchError(f"download failed (HTTP {resp.status_code})")
                mode = "ab" if resp.status_code == 206 else "wb"
                with part.open(mode) as fh:
                    for chunk in resp.iter_bytes(1 << 20):
                        fh.write(chunk)
        except httpx.TransportError as exc:
            if attempt == attempts:
                raise FetchError(f"download failed: {exc}") from exc
            continue
        if not size or part.stat().st_size == size:
            part.replace(dest)
            return
    raise FetchError("download did not complete")


def main(argv: Sequence[str] | None = None) -> int:
    out = mc3_dir()
    dest = out / FILE_NAME
    with httpx.Client(timeout=120, follow_redirects=True) as client:
        try:
            size = check_open(client)
            print(f"{FILE_NAME}: open access, {size} bytes", flush=True)
            if not dest.exists() or (size and dest.stat().st_size != size):
                download(client, dest, size)
        except FetchError as exc:
            print(f"BLOCKED: {exc}")
            return 2
    manifest = {
        "file_id": FILE_ID,
        "file_name": FILE_NAME,
        "size": dest.stat().st_size,
        "sha256": sha256_file(dest),
        "source": "https://gdc.cancer.gov/about-data/publications/mc3-2017",
    }
    (out / "mc3_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
