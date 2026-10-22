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


WIN_PATH = "C:" + chr(92) + "Users" + chr(92) + "h" + chr(92) + "index.html"


def _wslpath_run(calls: list[list[str]], *, wslpath_ok: bool) -> Any:
    def run(cmd: list[str], **_kw: Any) -> subprocess.CompletedProcess[str]:
        calls.append(cmd)
        if cmd[0] == "wslpath" and wslpath_ok:
            return subprocess.CompletedProcess(cmd, 0, stdout=WIN_PATH + chr(10))
        if cmd[0] in {"wslpath", "explorer.exe"} and (cmd[0] == "explorer.exe" or wslpath_ok):
            return subprocess.CompletedProcess(cmd, 1, stdout="")
        if cmd[0] == "wslpath":
            return subprocess.CompletedProcess(cmd, 1, stdout="")
        raise FileNotFoundError(cmd[0])

    return run


def test_file_url_is_converted_with_wslpath_for_explorer(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    calls: list[list[str]] = []
    monkeypatch.setattr(browser.subprocess, "run", _wslpath_run(calls, wslpath_ok=True))
    monkeypatch.setattr(browser.webbrowser, "open", lambda _u: pytest.fail("fell through"))
    _proc_version(monkeypatch, "microsoft")
    assert browser.open_url("file:///home/h/a%20b/index.html") is True
    assert ["wslpath", "-w", "/home/h/a b/index.html"] in calls
    assert calls[-1] == ["explorer.exe", WIN_PATH]


def test_wslpath_failure_skips_explorer(monkeypatch: pytest.MonkeyPatch) -> None:
    calls: list[list[str]] = []
    monkeypatch.setattr(browser.subprocess, "run", _wslpath_run(calls, wslpath_ok=False))
    monkeypatch.setattr(browser.webbrowser, "open", lambda _u: False)
    _proc_version(monkeypatch, "microsoft")
    assert browser.open_url("file:///home/h/index.html") is False
    assert "explorer.exe" not in [c[0] for c in calls]
