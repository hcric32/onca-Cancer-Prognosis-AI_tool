from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Any

import pytest

from onca import browser


def _fake_run(calls: list[list[str]], ok: set[str]) -> Any:
    def run(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[bytes]:
        calls.append(cmd)
        if cmd[0] not in ok:
            raise FileNotFoundError(cmd[0])
        return subprocess.CompletedProcess(cmd, 0)

    return run


def _proc_version(monkeypatch: pytest.MonkeyPatch, text: str | None) -> None:
    real = Path.read_text

    def read_text(self: Path, *a: Any, **k: Any) -> str:
        if self.as_posix() == "/proc/version":
            if text is None:
                raise FileNotFoundError
            return text
        return real(self, *a, **k)

    monkeypatch.setattr(Path, "read_text", read_text)


def test_wslview_is_tried_first(monkeypatch: pytest.MonkeyPatch) -> None:
    calls: list[list[str]] = []
    monkeypatch.setattr(browser.subprocess, "run", _fake_run(calls, {"wslview"}))
    monkeypatch.setattr(browser.webbrowser, "open", lambda _u: pytest.fail("fell through"))
    assert browser.open_url("http://x/") is True
    assert calls == [["wslview", "http://x/"]]


def test_explorer_only_on_wsl(monkeypatch: pytest.MonkeyPatch) -> None:
    calls: list[list[str]] = []
    opened: list[str] = []
    monkeypatch.setattr(browser.subprocess, "run", _fake_run(calls, {"explorer.exe"}))
    monkeypatch.setattr(browser.webbrowser, "open", lambda u: opened.append(u) or True)

    _proc_version(monkeypatch, "Linux version 5.15 microsoft-standard-WSL2")
    assert browser.open_url("http://x/") is True
    assert [c[0] for c in calls] == ["wslview", "explorer.exe"]
    assert opened == []

    calls.clear()
    _proc_version(monkeypatch, "Linux version 6.1 generic")
    assert browser.open_url("http://x/") is True
    assert [c[0] for c in calls] == ["wslview"]
    assert opened == ["http://x/"]


def test_returns_false_and_never_raises(monkeypatch: pytest.MonkeyPatch) -> None:
    calls: list[list[str]] = []
    monkeypatch.setattr(browser.subprocess, "run", _fake_run(calls, set()))
    _proc_version(monkeypatch, "microsoft")

    def boom(_u: str) -> bool:
        raise RuntimeError("no browser")

    monkeypatch.setattr(browser.webbrowser, "open", boom)
    assert browser.open_url("http://x/") is False
    monkeypatch.setattr(browser.webbrowser, "open", lambda _u: False)
    assert browser.open_url("http://x/") is False
    assert [c[0] for c in calls][:2] == ["wslview", "explorer.exe"]
