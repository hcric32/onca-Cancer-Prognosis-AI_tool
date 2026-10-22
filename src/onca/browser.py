"""Open a URL in the user's browser, from plain Linux or from WSL. Never raises."""

from __future__ import annotations

import re
import subprocess
import webbrowser
from pathlib import Path


def _is_wsl() -> bool:
    try:
        return "microsoft" in Path("/proc/version").read_text("utf-8", errors="replace").lower()
    except OSError:
        return False


def _run(cmd: list[str], *, need_zero: bool) -> bool:
    try:
        done = subprocess.run(cmd, check=False, capture_output=True, timeout=15)
    except (OSError, subprocess.SubprocessError):
        return False
    return done.returncode == 0 or not need_zero


def _file_url_to_windows(url: str) -> str | None:
    """A ``file:`` URL on WSL as a Windows path (via ``wslpath -w``), or None if that fails."""
    path = url[len("file://") :]
    path = re.sub(r"%([0-9A-Fa-f]{2})", lambda m: bytes.fromhex(m.group(1)).decode("latin-1"), path)
    try:
        path = path.encode("latin-1").decode("utf-8")
        done = subprocess.run(
            ["wslpath", "-w", path], check=False, capture_output=True, timeout=15, text=True
        )
    except (OSError, UnicodeError, subprocess.SubprocessError):
        return None
    out = done.stdout.strip()
    return out if done.returncode == 0 and out else None


def open_url(url: str) -> bool:
    """Try ``wslview``, then (on WSL) ``explorer.exe``, then the ``webbrowser`` module.

    Returns True on the first that succeeds. ``explorer.exe`` exits non-zero even when it opens
    the page, so for it "ran at all" counts as success.
    """
    try:
        if _run(["wslview", url], need_zero=True):
            return True
        if _is_wsl():
            target = _file_url_to_windows(url) if url.startswith("file://") else url
            if target is not None and _run(["explorer.exe", target], need_zero=False):
                return True
        return bool(webbrowser.open(url))
    except Exception:
        return False
