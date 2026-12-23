"""Replace a whole output directory (the evidence bundle, figures) or a set of files (the report)
so that a failure leaves the old ones."""

from __future__ import annotations

import contextlib
import os
import shutil
import uuid
from collections.abc import Callable, Mapping
from pathlib import Path


def write_directory(final: Path, fill: Callable[[Path], None]) -> Path:
    tmp = final.parent / f".{final.name}.tmp-{os.getpid()}"
    old = final.parent / f".{final.name}.old-{os.getpid()}"
    try:
        for stale in (tmp, old):
            if stale.exists():
                shutil.rmtree(stale)
        tmp.mkdir(parents=True)
        fill(tmp)
        if final.exists():
            os.replace(final, old)
        try:
            os.replace(tmp, final)
        except BaseException:
            if old.exists() and not final.exists():
                os.replace(old, final)
            raise
        if old.exists():
            shutil.rmtree(old, ignore_errors=True)
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    return final


def write_files(folder: Path, texts: Mapping[str, str]) -> None:
    """Write a set of text files that belong together. Every file is written under a temporary
    name first; if any cannot be put in place, those already replaced are put back."""
    folder.mkdir(parents=True, exist_ok=True)
    for name in texts:
        if (folder / name).is_dir():
            raise IsADirectoryError(f"{folder / name} is a folder")
    tag = uuid.uuid4().hex  # not the process id: two jobs of one server may write at once
    new = {name: folder / f".{name}.tmp-{tag}" for name in texts}
    old = {name: folder / f".{name}.old-{tag}" for name in texts}
    placed: list[str] = []
    try:
        for name, text in texts.items():
            new[name].write_text(text, encoding="utf-8", newline="\n")
        for name in texts:
            if (folder / name).exists():
                os.replace(folder / name, old[name])
            os.replace(new[name], folder / name)
            placed.append(name)
    except BaseException:
        for name in texts:
            with contextlib.suppress(OSError):
                if old[name].exists():
                    os.replace(old[name], folder / name)
                elif name in placed:
                    (folder / name).unlink()
            with contextlib.suppress(OSError):
                new[name].unlink(missing_ok=True)
        raise
    for path in old.values():
        with contextlib.suppress(OSError):
            path.unlink(missing_ok=True)
