"""Replace a whole output directory atomically (shared by the evidence bundle and figures)."""

from __future__ import annotations

import contextlib
import errno
import os
import shutil
import threading
import uuid
from collections.abc import Callable
from pathlib import Path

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
        tmp.mkdir(parents=True)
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
