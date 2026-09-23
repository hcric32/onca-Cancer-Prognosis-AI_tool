import hashlib
from pathlib import Path

import httpx
import pytest

from onca.reference.fetch import download
from onca.reference.sources import Source

BODY = b"hello"


def client() -> httpx.Client:
    return httpx.Client(
        transport=httpx.MockTransport(lambda req: httpx.Response(200, content=BODY))
    )


def test_download_verifies_checksum(tmp_path: Path) -> None:
    src = Source("k", "https://example.org/f", "f.txt", hashlib.sha256(BODY).hexdigest())
    path = download(src, tmp_path, client())
    assert path.read_bytes() == BODY


def test_download_rejects_tampered_file(tmp_path: Path) -> None:
    src = Source("k", "https://example.org/f", "f.txt", "0" * 64)
    with pytest.raises(ValueError, match="checksum"):
        download(src, tmp_path, client())
    assert not (tmp_path / "f.txt").exists()


def test_download_skips_when_already_verified(tmp_path: Path) -> None:
    src = Source("k", "https://example.org/f", "f.txt", hashlib.sha256(BODY).hexdigest())
    (tmp_path / "f.txt").write_bytes(BODY)
    failing = httpx.Client(transport=httpx.MockTransport(lambda req: httpx.Response(500)))
    assert download(src, tmp_path, failing).read_bytes() == BODY
