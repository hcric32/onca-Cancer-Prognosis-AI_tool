"""Uploads are stored under a random folder with a fixed file name."""

from __future__ import annotations

import io
from pathlib import Path

import pytest
from fastapi import UploadFile

from onca.ui.app import UiSettings
from onca.ui.uploads import UploadError, store_upload


def settings(tmp_path: Path) -> UiSettings:
    return UiSettings(data_dir=tmp_path, token="t" * 43, port=8765)


def upload(name: str | None, data: bytes) -> UploadFile:
    return UploadFile(file=io.BytesIO(data), filename=name)


def test_upload_name_never_used_as_path(tmp_path: Path) -> None:
    stored = store_upload(settings(tmp_path), upload("../../x.tsv", b"a\tb\n"))
    uploads = tmp_path / "ui" / "uploads"
    assert stored.name == "input.tsv" and stored.parent.parent == uploads
    assert len(stored.parent.name) == 32 and stored.read_bytes() == b"a\tb\n"
    assert not (tmp_path / "x.tsv").exists()


def test_upload_unicode_and_spaces(tmp_path: Path) -> None:
    stored = store_upload(settings(tmp_path), upload("tumeur é 1 .seg", b"x"))
    assert stored.name == "input.seg"
    stored = store_upload(settings(tmp_path), upload("my sample.SEG.gz", b"x"))
    assert stored.name == "input.seg.gz"


@pytest.mark.parametrize("name", [None, "", "noext", "weird.t$t", "a.toolongextension", "..\\.."])
def test_odd_names_become_txt(tmp_path: Path, name: str | None) -> None:
    assert store_upload(settings(tmp_path), upload(name, b"x")).name == "input.txt"


def test_backslash_separators_are_dropped(tmp_path: Path) -> None:
    name = "C:\\Users\\evil.tsv.exe"
    assert store_upload(settings(tmp_path), upload(name, b"x")).name == "input.exe"
    assert store_upload(settings(tmp_path), upload("a\\b.tsv", b"x")).name == "input.tsv"


def test_empty_upload_refused(tmp_path: Path) -> None:
    with pytest.raises(UploadError, match=r"The file is empty."):
        store_upload(settings(tmp_path), upload("a.tsv", b""))
    assert list((tmp_path / "ui" / "uploads").iterdir()) == []


def test_oversize_upload_refused_and_removed(tmp_path: Path) -> None:
    with pytest.raises(UploadError, match=r"The file is larger than 200 MB."):
        store_upload(settings(tmp_path), upload("a.tsv", b"x" * 11), max_bytes=10)
    assert list((tmp_path / "ui" / "uploads").iterdir()) == []
    assert store_upload(settings(tmp_path), upload("a.tsv", b"x" * 10), max_bytes=10).exists()
