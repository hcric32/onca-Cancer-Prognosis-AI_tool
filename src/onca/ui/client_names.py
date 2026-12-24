"""The user's own names for uploaded files and samples, kept on this computer only.

Uploads are stored under fixed names (input.tsv), so the names the user knows them by are saved
here for one purpose: the egress gate screens chat questions for them. They live beside, not in,
ui/inputs/<analysis>/, whose files are the inputs themselves."""

from __future__ import annotations

import json
import re
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

from onca.agent.egress import EgressGate
from onca.atomic import write_files
from onca.ui.app import UiSettings

NAME_NOT_SAVED = (
    "Onca could not save this file's name, so chat questions may not be checked for it before "
    "they are sent."
)


@dataclass(frozen=True)
class SavedNames:
    files: tuple[str, ...] = ()
    samples: tuple[str, ...] = ()
    all_known: bool = False  # False: names may be missing, so a chat says that they are


def _path(settings: UiSettings, name: str) -> Path:
    return settings.data_dir / "ui" / "input_names" / f"{name}.json"


def _load(path: Path) -> SavedNames:
    """No names, marked incomplete, when none were saved or the file is damaged. An OSError
    other than a missing file is raised: the names may still be there."""
    try:
        saved = json.loads(path.read_bytes())
        return SavedNames(
            tuple(str(x) for x in saved["files"]),
            tuple(str(x) for x in saved["samples"]),
            not saved.get("incomplete", False),
        )
    except (FileNotFoundError, ValueError, KeyError, TypeError, AttributeError):
        return SavedNames()


def saved_names(settings: UiSettings, name: str) -> SavedNames:
    try:
        return _load(_path(settings, name))
    except OSError:
        return SavedNames()


def save_client_names(
    settings: UiSettings,
    name: str,
    *,
    files: Iterable[str | None] = (),
    samples: Iterable[str | None] = (),
    all_known: bool = False,
) -> None:
    """Add names to those saved for an inputs folder (`name`). ``all_known``: these are all the
    names of its inputs; otherwise names that were missing before are still missing."""
    path = _path(settings, name)
    saved = _load(path)
    bases = [re.split(r"[\\/]", f)[-1] for f in files if f]
    data = {
        "files": list(dict.fromkeys([*saved.files, *(b for b in bases if b)])),
        "samples": list(dict.fromkeys([*saved.samples, *(s for s in samples if s)])),
        "incomplete": not (all_known or saved.all_known),
    }
    write_files(path.parent, {path.name: json.dumps(data)})


def protect_client_names(settings: UiSettings, name: str, gate: EgressGate) -> None:
    saved = saved_names(settings, name)
    gate.protect_client_names(saved.files, saved.samples)
