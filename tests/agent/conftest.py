from pathlib import Path

import pytest


@pytest.fixture(autouse=True)
def _isolated_data_dir(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Chat re-runs and figures write under ONCA_DATA_DIR; never let a test reach the real home."""
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "onca-data"))
