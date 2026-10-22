import re
from pathlib import Path

import pytest
from typer.testing import CliRunner

from onca.agent.audit import AuditLog
from onca.agent.egress import EgressGate
from onca.agent.model import FakeModel
from onca.agent.workspace import ChatWorkspace, open_in_browser
from onca.cli import app


def _no_launcher(*_a: object, **_k: object) -> None:
    raise FileNotFoundError("no wslview or explorer in tests")


def test_workspace_paths_are_lazy(tmp_path: Path) -> None:
    ws = ChatWorkspace(tmp_path, "abc123def456")
    assert ws.root == tmp_path / "chat" / "abc123def456"
    assert ws.run_dir("x1") == ws.root / "runs" / "x1"
    assert not (tmp_path / "chat").exists()


def test_default_session_id_is_12_hex(tmp_path: Path) -> None:
    ws = ChatWorkspace(tmp_path)
    assert re.fullmatch(r"[0-9a-f]{12}", ws.session_id)


def test_default_base_is_data_dir(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    assert ChatWorkspace(session_id="s").root == tmp_path / "chat" / "s"


def test_figure_dirs_never_reuse_a_number(tmp_path: Path) -> None:
    ws = ChatWorkspace(tmp_path, "s")
    first = ws.next_figure_dir()
    assert not ws.root.exists()  # a name only: nothing is created until figures are written
    first.mkdir(parents=True)
    assert first.name == "1" and ws.next_figure_dir().name == "2"


def test_open_in_browser_false_on_exception(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def boom(_url: str) -> bool:
        raise RuntimeError("no browser")

    monkeypatch.setattr("onca.browser.subprocess.run", _no_launcher)
    monkeypatch.setattr("webbrowser.open", boom)
    assert open_in_browser(tmp_path / "index.html") is False


def test_open_in_browser_opens_the_file_url(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    opened: list[str] = []

    def fake_open(url: str) -> bool:
        opened.append(url)
        return True

    monkeypatch.setattr("onca.browser.subprocess.run", _no_launcher)
    monkeypatch.setattr("webbrowser.open", fake_open)
    page = tmp_path / "index.html"
    assert open_in_browser(page) is True
    assert opened == [page.resolve().as_uri()]


def test_open_in_browser_reports_a_refusal(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("onca.browser.subprocess.run", _no_launcher)
    monkeypatch.setattr("webbrowser.open", lambda _url: False)
    assert open_in_browser(tmp_path / "index.html") is False


def test_local_entry_is_audited_and_listed(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    log = AuditLog(tmp_path / "audit")
    EgressGate(FakeModel([]), log).record_local("chat", "figure written: /x/index.html")
    [e] = log.entries()
    assert e.outcome == "local" and e.model == "none" and e.reason is not None
    assert "index.html" in e.reason
    out = CliRunner().invoke(app, ["egress", "log"])
    assert "local" in out.output
    assert "sent (outcome not recorded)" not in out.output
