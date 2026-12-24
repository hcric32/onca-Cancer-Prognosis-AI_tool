"""Uploaded files are stored under a random folder with a fixed name; the client's file name
is never used as a path."""

from __future__ import annotations

import contextlib
import re
import shutil
import time
import uuid
from collections.abc import Iterator
from pathlib import Path
from typing import IO

from fastapi import UploadFile

from onca.config import private_dir
from onca.ui.app import UiSettings

try:
    import fcntl
except ImportError:  # not on Windows
    fcntl = None  # type: ignore[assignment]

MAX_UPLOAD_BYTES = 200_000_000
EXTENSION = re.compile(r"^\.[A-Za-z0-9]{1,8}(\.gz)?$")
MUTATION_EXTENSIONS = (".maf", ".vcf", ".gz")
_CHUNK = 1 << 20
UPLOAD_FOLDER = re.compile(r"[0-9a-f]{32}")
STORED_UPLOAD = re.compile(r"input\.[a-z0-9]{1,8}(\.gz)?")
ABANDONED_AFTER_S = 86_400.0  # no job runs for a day


class UploadError(Exception):
    """A refused upload; the message is safe to show."""


def _extension(filename: str | None) -> str:
    # Take the text after the last separator of either kind, then the suffix of that.
    base = re.split(r"[\\/]", filename or "")[-1]
    lower = base.lower()
    suffix = Path(lower[:-3]).suffix + ".gz" if lower.endswith(".gz") else Path(lower).suffix
    return suffix if EXTENSION.fullmatch(suffix) else ".txt"


def _uploads_dir(settings: UiSettings) -> Path:
    return settings.data_dir / "ui" / "uploads"


def _lock_file(settings: UiSettings) -> IO[bytes]:
    folder = settings.data_dir / "ui"
    private_dir(folder, exist_ok=True)
    return (folder / "uploads.lock").open("ab")


@contextlib.contextmanager
def hold_uploads(settings: UiSettings) -> Iterator[None]:
    """Mark the uploads folder as in use for a while, or until this process ends, however it
    ends. Several servers may hold it at once. Where it cannot be marked, work goes on."""
    with contextlib.ExitStack() as held:
        with contextlib.suppress(OSError):
            lock = held.enter_context(_lock_file(settings))
            if fcntl is not None:
                fcntl.flock(lock, fcntl.LOCK_SH)
        yield


def _is_abandoned(folder: Path) -> bool:
    """A folder store_upload made: its name, nothing in it but the upload, and a day old."""
    if folder.is_symlink() or not folder.is_dir() or not UPLOAD_FOLDER.fullmatch(folder.name):
        return False
    return time.time() - folder.stat().st_mtime > ABANDONED_AFTER_S and all(
        STORED_UPLOAD.fullmatch(p.name) and p.is_file() and not p.is_symlink()
        for p in folder.iterdir()
    )


def clear_abandoned_uploads(settings: UiSettings) -> int:
    """Remove the temporary uploads of an Onca that was stopped mid-job; returns how many.

    Called before this server takes any upload. Nothing is removed while another Onca holds the
    uploads (hold_uploads), or where the system has no file locks to tell."""
    if fcntl is None or not _uploads_dir(settings).is_dir():
        return 0
    removed = 0
    with contextlib.ExitStack() as held:
        try:
            lock = held.enter_context(_lock_file(settings))
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            return 0
        for folder in _uploads_dir(settings).iterdir():
            try:
                if _is_abandoned(folder):
                    shutil.rmtree(folder)
                    removed += 1
            except OSError:
                continue
    return removed


def store_upload(
    settings: UiSettings,
    upload: UploadFile,
    *,
    max_bytes: int = MAX_UPLOAD_BYTES,
    allowed: tuple[str, ...] | None = None,
) -> Path:
    """Store an upload; ``allowed`` limits it to those file endings (``.gz`` may follow any)."""
    suffix = _extension(upload.filename)
    if allowed is not None and not suffix.endswith(allowed):
        raise UploadError(f"This file type is not accepted here (use {', '.join(allowed)}).")
    folder = _uploads_dir(settings) / uuid.uuid4().hex
    private_dir(folder)
    target = folder / f"input{suffix}"
    size = 0
    try:
        with target.open("wb") as out:
            while chunk := upload.file.read(_CHUNK):
                size += len(chunk)
                if size > max_bytes:
                    raise UploadError("The file is larger than 200 MB.")
                out.write(chunk)
        if size == 0:
            raise UploadError("The file is empty.")
    except BaseException:
        shutil.rmtree(folder, ignore_errors=True)
        raise
    return target
