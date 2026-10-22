"""Open a URL in the user's browser, from plain Linux or from WSL. Never raises."""

from __future__ import annotations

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


def open_url(url: str) -> bool:
    """Try ``wslview``, then (on WSL) ``explorer.exe``, then the ``webbrowser`` module.

    Returns True on the first that succeeds. ``explorer.exe`` exits non-zero even when it opens
    the page, so for it "ran at all" counts as success.
    """
    try:
        if _run(["wslview", url], need_zero=True):
            return True
        if _is_wsl() and _run(["explorer.exe", url], need_zero=False):
            return True
        return bool(webbrowser.open(url))
    except Exception:
        return False
