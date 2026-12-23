"""The pages say truthfully what is sent to the model (SEC-07)."""

from __future__ import annotations

from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from onca.agent.compare_chat import role_of
from tests.ui.test_chat import NAME, make_analysis

SENT = "sent over the internet to Anthropic's Claude model"


@pytest.fixture(autouse=True)
def _api_key(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("ANTHROPIC_API_KEY", "test-key-not-real")


def test_analysis_page_says_what_chat_and_report_send(
    ui_client: TestClient, tmp_path: Path
) -> None:
    make_analysis(tmp_path)
    html = ui_client.get(f"/analysis/{NAME}").text
    report = html[html.index('id="report-form"') : html.index('id="key-numbers"')]
    chat = html[html.index('id="chat-details"') :]
    assert f"A summary of the findings is {SENT}" in report
    assert f"Your question and a summary of the findings are {SENT}" in chat
    for text in (report, chat):
        assert "including the genome positions of called regions" in text
        assert "not your segments" not in text


def test_comparison_form_says_which_labels_are_sent(ui_client: TestClient, tmp_path: Path) -> None:
    make_analysis(tmp_path)
    html = ui_client.get("/compare").text
    assert "only ever sees tumours as letters" not in html
    assert "Tumour labels stay on this computer; a chat" not in html
    named = "primary, met, metastasis, recurrence, relapse, before, after, baseline or tumour"
    assert named in html
    for word in named.replace(" or ", ", ").split(", "):
        assert role_of(word) == word  # these do leave, so the page must name them
