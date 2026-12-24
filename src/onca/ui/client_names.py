"""The user's own names for uploaded files and samples, kept on this computer only.

Uploads are stored under fixed names (input.tsv), so the names the user knows them by are saved
here for one purpose: the egress gate screens chat questions for them. They live beside, not in,
ui/inputs/<analysis>/, whose files are the inputs themselves."""

from __future__ import annotations

import json
import re
from collections.abc import Iterable
from pathlib import Path

from onca.agent.egress import EgressGate
from onca.config import private_dir
from onca.ui.app import UiSettings


def _path(settings: UiSettings, name: str) -> Path:
    return settings.data_dir / "ui" / "input_names" / f"{name}.json"


def _read(settings: UiSettings, name: str) -> dict[str, list[str]]:
    path = _path(settings, name)
    if not path.is_file():
        return {"files": [], "samples": []}
    saved = json.loads(path.read_text(encoding="utf-8"))
    return {key: [str(x) for x in saved[key]] for key in ("files", "samples")}


def save_client_names(
    settings: UiSettings,
    name: str,
    *,
    files: Iterable[str | None] = (),
    samples: Iterable[str | None] = (),
) -> None:
    """Add names to those saved for an inputs folder (`name`)."""
    saved = _read(settings, name)
    bases = [re.split(r"[\\/]", f)[-1] for f in files if f]
    saved["files"] = list(dict.fromkeys([*saved["files"], *(b for b in bases if b)]))
    saved["samples"] = list(dict.fromkeys([*saved["samples"], *(s for s in samples if s)]))
    path = _path(settings, name)
    private_dir(path.parent, exist_ok=True)
    path.write_text(json.dumps(saved), encoding="utf-8")


def protect_client_names(settings: UiSettings, name: str, gate: EgressGate) -> None:
    saved = _read(settings, name)
    gate.protect_client_names(saved["files"], saved["samples"])
