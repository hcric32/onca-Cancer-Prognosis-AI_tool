"""Uploaded files are stored under a random folder with a fixed name; the client's file name
is never used as a path."""

from __future__ import annotations

import re
import shutil
import uuid
from pathlib import Path

from fastapi import UploadFile

from onca.config import private_dir
from onca.ui.app import UiSettings

MAX_UPLOAD_BYTES = 200_000_000
EXTENSION = re.compile(r"^\.[A-Za-z0-9]{1,8}(\.gz)?$")
MUTATION_EXTENSIONS = (".maf", ".vcf", ".gz")
_CHUNK = 1 << 20


class UploadError(Exception):
    """A refused upload; the message is safe to show."""


def _extension(filename: str | None) -> str:
    # Take the text after the last separator of either kind, then the suffix of that.
    base = re.split(r"[\\/]", filename or "")[-1]
    lower = base.lower()
    suffix = Path(lower[:-3]).suffix + ".gz" if lower.endswith(".gz") else Path(lower).suffix
    return suffix if EXTENSION.fullmatch(suffix) else ".txt"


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
    folder = settings.data_dir / "ui" / "uploads" / uuid.uuid4().hex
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
