"""The chat panel's page script (static/chat.js), run by node against a scripted server
(chat_page.js). Skipped when node is not installed."""

from __future__ import annotations

import json
import shutil
import subprocess
from pathlib import Path
from typing import Any

import pytest

NODE = shutil.which("node") or shutil.which("node.exe")  # node.exe: Windows node from WSL
ROOT = Path(__file__).resolve().parents[2]
SCRIPT = "src/onca/ui/static/chat.js"

pytestmark = pytest.mark.skipif(NODE is None, reason="node is not installed")


def play(scenario: str) -> Any:
    """The result of one chat_page.js scenario. Paths are relative so any node can read them."""
    assert NODE is not None
    out = subprocess.run(
        [NODE, "tests/ui/chat_page.js", SCRIPT, scenario],
        cwd=ROOT,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=60,
        check=True,
    )
    return json.loads(out.stdout)


def test_preview_ticked_while_the_chat_opens_applies_before_the_question() -> None:
    out = play("tick_while_opening")
    assert out["calls"] == [
        ["/chat/open", {"kind": "analysis", "name": "n", "preview": "false"}],
        ["/chat/c1/preview", {"on": "true"}],
        ["/chat/c1/ask", {"text": "first", "preview": "true"}],
        ["/chat/c1/ask", {"text": "second", "preview": "true"}],
    ]
    assert out["checked"] is True


def test_nothing_is_sent_when_preview_cannot_be_turned_on() -> None:
    out = play("tick_while_opening_fails")
    assert [url for url, _ in out["calls"]] == ["/chat/open", "/chat/c1/preview"]
    assert out["checked"] is False  # the box never shows a preview that is not in effect
    assert out["error"] == "Preview could not be turned on: requests are still sent without it."
    assert out["ask_disabled"] is False


def test_preview_ticked_during_a_question_is_sent_at_once() -> None:
    out = play("tick_during_question")
    assert out["calls"][-1] == ["/chat/c1/preview", {"on": "true"}]
    assert (out["before"], out["after"]) == (False, True)
