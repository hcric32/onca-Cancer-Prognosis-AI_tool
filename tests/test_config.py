from pathlib import Path

import pytest

from onca.config import data_dir, data_dir_warnings


def test_env_override(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    assert data_dir() == tmp_path


def test_default_is_home(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("ONCA_DATA_DIR", raising=False)
    assert data_dir() == Path.home() / "onca-data"


def test_warns_about_cloud_synced_locations() -> None:
    assert data_dir_warnings(Path("/mnt/c/Users/Harry/OneDrive/data"))
    assert data_dir_warnings(Path("/home/harry/onca-data")) == []
