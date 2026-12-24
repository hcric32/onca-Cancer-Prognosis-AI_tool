"""A limit on how large a gzip-compressed input file may be once unpacked."""

from __future__ import annotations

import gzip
from pathlib import Path

from onca.errors import InputError

MAX_UNPACKED_BYTES = 1_000_000_000
_CHUNK = 1 << 20


def check_unpacked_size(path: Path) -> None:
    """Refuse a gzip file that is too large to read into memory. Nothing is kept in memory here;
    a damaged file raises what gzip raises."""
    total = 0
    with gzip.open(path, "rb") as f:
        while chunk := f.read(_CHUNK):
            total += len(chunk)
            if total > MAX_UNPACKED_BYTES:
                raise InputError("The file is larger than 1 GB once unpacked.")
