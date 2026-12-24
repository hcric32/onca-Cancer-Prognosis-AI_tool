"""Starting `onca ui`: when the browser opens, and clearing uploads an earlier run left."""

from __future__ import annotations

import os
import socket
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.request
from pathlib import Path

import pytest

from onca.ui import launch
from onca.ui.app import UiSettings
from onca.ui.uploads import clear_abandoned_uploads, hold_uploads

fcntl = pytest.importorskip("fcntl")
DAY = 86_400


def settings(tmp_path: Path) -> UiSettings:
    return UiSettings(data_dir=tmp_path, token="t" * 43, port=8765)


def upload(tmp_path: Path, name: str, *files: str, age_s: float = 2 * DAY) -> Path:
    folder = tmp_path / "ui" / "uploads" / name
    folder.mkdir(parents=True)
    for file in files:
        (folder / file).write_text("x")
    then = time.time() - age_s
    os.utime(folder, (then, then))
    return folder


def test_only_abandoned_uploads_are_removed(tmp_path: Path) -> None:
    gone = [
        upload(tmp_path, "a" * 32, "input.tsv"),
        upload(tmp_path, "b" * 32, "input.vcf.gz"),
        upload(tmp_path, "c" * 32),  # stopped before the file was made
    ]
    kept = [
        upload(tmp_path, "d" * 32, "input.tsv", age_s=3600),  # may belong to a job still running
        upload(tmp_path, "e" * 32, "input.tsv", "notes.txt"),  # something Onca did not put there
        upload(tmp_path, "my uploads", "input.tsv"),
        upload(tmp_path, "f" * 32, "tumour.tsv"),
    ]
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "input.tsv").write_text("x")
    link = tmp_path / "ui" / "uploads" / ("0" * 32)
    link.symlink_to(outside)
    others = []
    for place in ("ui/inputs/a", "ui/work/" + "a" * 32, "analyses/a", "ui/reports/a"):
        (tmp_path / place).mkdir(parents=True)
        others.append(tmp_path / place / "input.tsv")
        others[-1].write_text("x")
        os.utime(tmp_path / place, (1, 1))
    assert clear_abandoned_uploads(settings(tmp_path)) == 3
    assert not any(p.exists() for p in gone)
    assert all(p.is_dir() for p in kept) and link.is_symlink()
    assert all(p.is_file() for p in others) and (outside / "input.tsv").is_file()


def test_nothing_is_removed_while_another_onca_runs(tmp_path: Path) -> None:
    old = upload(tmp_path, "a" * 32, "input.tsv")
    code = (
        "import sys; from pathlib import Path; from onca.ui.app import UiSettings;"
        "from onca.ui.uploads import hold_uploads;"
        "h = hold_uploads(UiSettings(Path(sys.argv[1]), 't', 1)); h.__enter__();"
        "print('ready', flush=True);"
        "sys.stdin.read()"
    )
    other = subprocess.Popen(
        [sys.executable, "-c", code, str(tmp_path)],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
    )
    try:
        assert other.stdout is not None and other.stdout.readline() == "ready\n"
        assert clear_abandoned_uploads(settings(tmp_path)) == 0
        assert old.is_dir()
    finally:
        other.communicate("")
    with hold_uploads(settings(tmp_path)):  # this run's own hold, taken after its clean-up
        assert old.is_dir()
    assert clear_abandoned_uploads(settings(tmp_path)) == 1


def test_the_browser_opens_once_onca_answers(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    old = upload(tmp_path, "a" * 32, "input.tsv")
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    seen: list[object] = []
    servers: list[launch.Server] = []
    real = launch.Server

    def server(*args: object, **kwargs: object) -> launch.Server:
        servers.append(real(*args, **kwargs))  # type: ignore[arg-type]
        return servers[0]

    def browser(url: str) -> bool:
        class Stay(urllib.request.HTTPRedirectHandler):
            def redirect_request(self, *a: object) -> None:  # type: ignore[override]
                return None

        try:
            urllib.request.build_opener(Stay).open(url, timeout=5)
        except urllib.error.HTTPError as exc:
            seen.append(exc.code)
        except OSError as exc:
            seen.append(repr(exc))
        servers[0].should_exit = True
        return True

    monkeypatch.setattr(launch, "Server", server)
    monkeypatch.setattr(launch, "open_url", browser)
    stop = threading.Timer(20, lambda: setattr(servers[0], "should_exit", True))
    stop.start()
    launch.serve(port, open_browser=True)
    stop.cancel()
    assert seen == [303]  # the start link was answered, not refused
    assert not old.exists()
    assert "Removed 1 upload left by an earlier run." in capsys.readouterr().out


def test_a_taken_port_ends_with_an_error_and_no_browser(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    opened: list[str] = []
    monkeypatch.setattr(launch, "open_url", opened.append)
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        s.listen()
        with pytest.raises(SystemExit) as exc:
            launch.serve(s.getsockname()[1], open_browser=True)
    assert exc.value.code and opened == []


def test_onca_starts_where_the_uploads_cannot_be_marked(tmp_path: Path) -> None:
    (tmp_path / "ui").write_text("in the way")
    assert clear_abandoned_uploads(settings(tmp_path)) == 0
    with hold_uploads(settings(tmp_path)):
        pass
