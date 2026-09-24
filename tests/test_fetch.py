import hashlib
from pathlib import Path

import httpx
import pytest

import onca.reference.fetch as fetch_module
from onca.reference.fetch import download, fetch_pancanatlas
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


def test_fetch_pancanatlas_downloads_all_sources(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    bodies = {"a.txt": b"alpha", "b.txt": b"bravo"}
    sources = (
        Source(
            "one",
            "https://example.org/a.txt",
            "a.txt",
            hashlib.sha256(bodies["a.txt"]).hexdigest(),
        ),
        Source(
            "two",
            "https://example.org/b.txt",
            "b.txt",
            hashlib.sha256(bodies["b.txt"]).hexdigest(),
        ),
    )
    monkeypatch.setattr(fetch_module, "PANCANATLAS", sources)

    def handler(request: httpx.Request) -> httpx.Response:
        name = request.url.path.rsplit("/", 1)[-1]
        return httpx.Response(200, content=bodies[name])

    fake_client = httpx.Client(transport=httpx.MockTransport(handler))
    dest = fetch_pancanatlas(tmp_path, fake_client)
    assert (dest / "a.txt").read_bytes() == bodies["a.txt"]
    assert (dest / "b.txt").read_bytes() == bodies["b.txt"]
