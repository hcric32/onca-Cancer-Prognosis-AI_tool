"""Tumour data that Onca writes under ONCA_DATA_DIR is readable by the user's account only
(SEC-10). Folders that are already there, and folders elsewhere, keep their permissions."""

from __future__ import annotations

import os
from collections.abc import Iterator
from pathlib import Path

import pytest
from typer.testing import CliRunner

from onca.atomic import write_directory, write_files
from onca.cli import app
from onca.config import private_dir
from tests.helpers import busy_profile
from tests.test_cli import write_segments

pytestmark = pytest.mark.skipif(os.name == "nt", reason="needs Unix file permissions")


@pytest.fixture
def data(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Iterator[Path]:
    folder = tmp_path / "onca-data"
    monkeypatch.setenv("ONCA_DATA_DIR", str(folder))
    old = os.umask(0o022)
    try:
        yield folder
    finally:
        os.umask(old)


def mode(path: Path) -> int:
    return path.stat().st_mode & 0o777


def test_new_folders_are_private_and_existing_ones_are_left_alone(data: Path) -> None:
    (data / "analyses").mkdir(parents=True)
    private_dir(data / "analyses" / "a" / "b")
    assert mode(data / "analyses") == 0o755
    assert mode(data / "analyses" / "a") == mode(data / "analyses" / "a" / "b") == 0o700
    write_directory(data / "comparisons" / "c", lambda tmp: None)
    write_files(data / "ui" / "reports" / "a" / "1", {"report.md": "r"})
    for made in ("comparisons", "comparisons/c", "ui", "ui/reports", "ui/reports/a/1"):
        assert mode(data / made) == 0o700, made
    private_dir(data / "analyses", exist_ok=True)
    assert mode(data / "analyses") == 0o755
    with pytest.raises(FileExistsError):
        private_dir(data / "analyses")


@pytest.mark.parametrize("exists", [True, False])
def test_a_linked_top_folder_is_private_too(data: Path, tmp_path: Path, exists: bool) -> None:
    big = tmp_path / "big-disk" / "onca"
    big.parent.mkdir()
    if exists:
        big.mkdir()
    data.mkdir()
    (data / "analyses").symlink_to(big)
    private_dir(data / "analyses" / "a" / "b")
    private_dir(big / "c")  # the same place by its other name
    for made in ("a", "a/b", "c"):
        assert mode(big / made) == 0o700, made
    assert mode(big) == (0o755 if exists else 0o700)
    assert mode(big.parent) == 0o755
    write_directory(data / "analyses" / "d", lambda tmp: None)
    assert mode(big / "d") == 0o700


def test_reference_data_and_other_places_are_unchanged(data: Path, tmp_path: Path) -> None:
    write_directory(data / "reference" / "r", lambda tmp: None)
    write_directory(tmp_path / "elsewhere" / "e", lambda tmp: None)
    for made in (data / "reference" / "r", tmp_path / "elsewhere", tmp_path / "elsewhere" / "e"):
        assert mode(made) == 0o755


def test_an_analysis_made_in_the_data_folder_is_private(data: Path, tmp_path: Path) -> None:
    seg = write_segments(tmp_path / "seg.tsv", busy_profile())
    args = ["analyse", str(seg), "--build", "GRCh38", "--cancer-type", "BRCA", "--out"]
    done = CliRunner().invoke(app, [*args, str(data / "analyses" / "t")])
    assert done.exit_code == 0, done.output
    assert mode(data / "analyses" / "t") == mode(data / "analyses" / "t" / "evidence") == 0o700


def test_onca_ui_warns_about_a_synced_data_folder(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", "/tmp/OneDrive/onca-data")
    monkeypatch.setattr("onca.ui.launch.serve", lambda port, open_browser: None)
    assert "cloud-synced folder (onedrive)" in CliRunner().invoke(app, ["ui"]).output
