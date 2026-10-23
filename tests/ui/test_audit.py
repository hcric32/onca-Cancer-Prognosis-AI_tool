"""The "What was sent" page (browser-UI Task 9). Synthetic entries only."""

from __future__ import annotations

import re
from pathlib import Path

from fastapi.testclient import TestClient
from typer.testing import CliRunner

from onca.agent.audit import AuditLog, default_audit_dir
from onca.agent.commands import UNRECORDED, egress_app


def seed(tmp_path: Path) -> dict[str, str]:
    log = AuditLog(default_audit_dir())
    sent = log.record("chat", "claude-opus-5-5", "sent", request={"messages": ["<b>hi</b>"]})
    log.record(
        "chat",
        "claude-opus-5-5",
        "ok",
        response={"text": "fine"},
        input_tokens=1000,
        output_tokens=200,
        request_entry=sent.id,
    )
    lonely = log.record("report", "claude-opus-5-5", "sent", request={"a": 1})
    local = log.record("chat", "local", "local", reason="re-run")
    blocked = log.record("chat", "claude-opus-5-5", "blocked", reason="a label")
    odd = log.record("chat", "some-other-model", "ok", input_tokens=5, output_tokens=5)
    return {"lonely": lonely.id, "local": local.id, "blocked": blocked.id, "odd": odd.id}


def page_rows(html: str) -> dict[str, str]:
    return dict(re.findall(r'<tr class="entry" data-id="([0-9a-f]+)" data-outcome="([^"]*)"', html))


def test_audit_lists_entries_like_cli(ui_client: TestClient, tmp_path: Path) -> None:
    ids = seed(tmp_path)
    with (default_audit_dir() / "2020-01-01.jsonl").open("w") as fh:
        fh.write("not json\n")
    html = ui_client.get("/audit").text
    rows = page_rows(html)
    cli = CliRunner().invoke(egress_app, ["log"])
    assert cli.exit_code == 0
    lines = [ln for ln in cli.stdout.splitlines() if re.match(r"^[0-9a-f]{12}  ", ln)]
    assert len(lines) == len(rows) == 6
    for line in lines:
        entry_id = line.split()[0]
        assert rows[entry_id] in line
    assert rows[ids["lonely"]] == UNRECORDED
    assert rows[ids["local"]] == "local"
    assert "could not be read" in html and "may be incomplete" in html
    assert "approximate" in html
    assert "unknown" in html  # the model with no price
    assert "$0.0080" in html  # 1000 in + 200 out at 4 / 20 per Mtok
    assert "a label" in html


def test_audit_date_filter(ui_client: TestClient, tmp_path: Path) -> None:
    seed(tmp_path)
    assert page_rows(ui_client.get("/audit", params={"date": "2001-01-01"}).text) == {}
    assert "No requests recorded." in ui_client.get("/audit", params={"date": "2001-01-01"}).text


def test_audit_entry_pretty_json_escaped(ui_client: TestClient, tmp_path: Path) -> None:
    seed(tmp_path)
    entry = AuditLog(default_audit_dir()).entries()[0]
    page = ui_client.get(f"/audit/{entry.id}")
    assert page.status_code == 200
    assert "&lt;b&gt;hi&lt;/b&gt;" in page.text
    assert "<b>hi</b>" not in page.text
    assert '  "messages": [' in page.text.replace("&#34;", '"') or "&#34;messages&#34;" in page.text
    assert ui_client.get("/audit/nothere").status_code == 404
    assert ui_client.get("/audit/aaaaaaaaaaaa").status_code == 404


def test_audit_bad_date_400(ui_client: TestClient) -> None:
    for bad in ("2026-13-01", "yesterday", "20261001", "2026-1-1", "../x"):
        assert ui_client.get("/audit", params={"date": bad}).status_code == 400
