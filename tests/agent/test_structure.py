"""Structural guarantees: one network path (M1b §3)."""

import re
from pathlib import Path

SRC = Path(__file__).resolve().parents[2] / "src" / "onca"


def _py_files() -> list[Path]:
    return [p for p in SRC.rglob("*.py") if "__pycache__" not in p.parts]


def test_only_model_module_imports_anthropic() -> None:
    pattern = re.compile(r"^\s*(?:import anthropic|from anthropic\b)", re.M)
    importers = {
        p.relative_to(SRC).as_posix() for p in _py_files() if pattern.search(p.read_text("utf-8"))
    }
    assert importers == {"agent/model.py"}


def test_only_egress_calls_an_adapter() -> None:
    pattern = re.compile(r"\.complete\(")
    callers = {
        p.relative_to(SRC).as_posix() for p in _py_files() if pattern.search(p.read_text("utf-8"))
    }
    assert callers <= {"agent/egress.py"}
