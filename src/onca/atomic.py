"""Replace a whole output directory (the evidence bundle, figures) or a set of files (the report)
so that a failure leaves the old ones."""

from __future__ import annotations

import contextlib
import errno
import os
import shutil
import threading
import uuid
from collections.abc import Callable, Mapping
from pathlib import Path

from onca.config import private_dir

_locks: dict[Path, threading.Lock] = {}
_locks_guard = threading.Lock()


def _lock_for(final: Path) -> threading.Lock:
    with _locks_guard:
        return _locks.setdefault(final.resolve(), threading.Lock())


def write_directory(final: Path, fill: Callable[[Path], None]) -> Path:
    """Fill a new directory and swap it in for `final`. Writers to the same folder take turns
    within this process; between processes the last one wins. Their files never mix."""
    with _lock_for(final):
        return _write(final, fill)


def _write(final: Path, fill: Callable[[Path], None]) -> Path:
    call = f"{os.getpid()}-{uuid.uuid4().hex[:12]}"  # unique per call, not only per process
    tmp = final.parent / f".{final.name}.tmp-{call}"
    old = final.parent / f".{final.name}.old-{call}"
    try:
        private_dir(tmp)
        fill(tmp)
        _swap(tmp, final, old)
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    return final


def _swap(tmp: Path, final: Path, old: Path) -> None:
    while True:
        # Not found: nothing there yet, or another process is swapping its own in.
        with contextlib.suppress(FileNotFoundError):
            os.replace(final, old)
        try:
            os.replace(tmp, final)
        except BaseException as exc:
            taken = isinstance(exc, OSError) and (
                exc.errno in (errno.ENOTEMPTY, errno.EEXIST) or final.exists()
            )
            if not taken:
                if old.exists() and not final.exists():
                    os.replace(old, final)
                raise
            # another process put its folder there first: replace that one
            shutil.rmtree(old, ignore_errors=True)
        else:
            shutil.rmtree(old, ignore_errors=True)
            return


def write_files(folder: Path, texts: Mapping[str, str]) -> None:
    """Write a set of text files that belong together. Every file is written under a temporary
    name first; if any cannot be put in place, those already replaced are put back."""
    private_dir(folder, exist_ok=True)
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
