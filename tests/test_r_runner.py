from pathlib import Path

import pytest

from onca.errors import ToolError
from onca.tools import r_runner


def test_missing_rscript_gives_actionable_error(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(r_runner.shutil, "which", lambda _: None)
    with pytest.raises(ToolError, match="pixi"):
        r_runner.run_rscript(Path("x.R"), [])


def test_bundled_script_exists() -> None:
    assert r_runner.r_script("cin_signatures_drews.R").is_file()
