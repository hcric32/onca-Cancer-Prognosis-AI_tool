import hashlib
import io
import tarfile
from pathlib import Path

import httpx
import pytest

import onca.reference.fetch as fetch_module
from onca.reference.fetch import download, fetch_ascat, fetch_pancanatlas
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


def _release(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, names: list[str]) -> httpx.Client:
    """A served ASCAT-like release: summary.tsv and segments.tar.gz with one file per name."""
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tar:
        folder = tarfile.TarInfo("segments")
        folder.type, folder.mode = tarfile.DIRTYPE, 0o755
        tar.addfile(folder)
        for n in names:
            info = tarfile.TarInfo(f"segments/{n}.segments.txt")
            info.size = len(n)
            tar.addfile(info, io.BytesIO(n.encode()))
    bodies = {"summary.tsv": b"name\n", "segments.tar.gz": buf.getvalue()}
    monkeypatch.setattr(
        fetch_module,
        "ASCAT_TCGA_HG19",
        tuple(
            Source(k, f"https://example.org/{f}", f, hashlib.sha256(bodies[f]).hexdigest())
            for k, f in (("summary", "summary.tsv"), ("segments", "segments.tar.gz"))
        ),
    )
    return httpx.Client(
        transport=httpx.MockTransport(
            lambda req: httpx.Response(200, content=bodies[req.url.path.rsplit("/", 1)[-1]])
        )
    )


def _unpacked(dest: Path) -> dict[str, str]:
    return {p.name.split(".")[0]: p.read_text() for p in (dest / "segments").iterdir()}


NAMES = ["A", "BB", "CCC", "DDDD", "EEEEE"]


# REF-2
def test_interrupted_unpacking_leaves_no_segments_folder(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    http = _release(tmp_path, monkeypatch, NAMES)

    def stop_after_one(self: tarfile.TarFile, path: Path, **_kw: object) -> None:
        self.extract("segments/A.segments.txt", path, filter="data")
        raise KeyboardInterrupt

    with monkeypatch.context() as m:
        m.setattr(tarfile.TarFile, "extractall", stop_after_one)
        with pytest.raises(KeyboardInterrupt):
            fetch_ascat(tmp_path / "raw", http)
    assert not (tmp_path / "raw" / "segments").exists()
    assert _unpacked(fetch_ascat(tmp_path / "raw", http)) == {n: n for n in NAMES}
    assert sorted(p.name for p in (tmp_path / "raw").iterdir()) == [
        "segments",
        "segments.tar.gz",
        "summary.tsv",
    ]


def test_partial_or_changed_segments_folder_is_repaired(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    http = _release(tmp_path, monkeypatch, NAMES)
    dest = fetch_ascat(tmp_path / "raw", http)
    (dest / "segments" / "CCC.segments.txt").unlink()
    (dest / "segments" / "EEEEE.segments.txt").write_text("cut")
    assert _unpacked(fetch_ascat(dest, http)) == {n: n for n in NAMES}


def test_complete_segments_folder_is_not_unpacked_again(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    http = _release(tmp_path, monkeypatch, NAMES)
    dest = fetch_ascat(tmp_path / "raw", http)
    before = (dest / "segments").stat().st_ino
    assert (fetch_ascat(dest, http) / "segments").stat().st_ino == before
