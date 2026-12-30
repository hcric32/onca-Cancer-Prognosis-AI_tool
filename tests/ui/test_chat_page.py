"""The chat panel's page script (static/chat.js), run by node against a scripted server
(chat_page.js). Skipped when node is not installed."""

from __future__ import annotations

import json
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any

import pytest

from onca.agent.chat import RunCard
from onca.agent.model import text_response, tool_response
from onca.agent.reruns import DiffOut
from tests.agent.support import answer_json
from tests.agent.test_compare_reruns import GAIN_15, compare_session_with_profiles, rerun

NODE = shutil.which("node") or shutil.which("node.exe")  # node.exe: Windows node from WSL
ROOT = Path(__file__).resolve().parents[2]
SCRIPT = "src/onca/ui/static/chat.js"

NOT_ON = (
    "Your question was not sent. Preview could not be turned on: requests are still sent "
    "without it. Ask again to send it."
)

pytestmark = pytest.mark.skipif(NODE is None, reason="node is not installed")


def play(scenario: str, *args: str) -> Any:
    """The result of one chat_page.js scenario. Paths are relative so any node can read them."""
    assert NODE is not None
    out = subprocess.run(
        [NODE, "tests/ui/chat_page.js", SCRIPT, scenario, *args],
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
    assert out["error"] == NOT_ON
    assert out["ask_disabled"] is False


def test_a_question_held_back_by_a_failed_preview_change_says_so() -> None:
    for failure in ("0", "500"):
        out = play("ask_after_failed_preview", failure)
        assert out["sent"] == [] and out["text"] == "second" and out["checked"] is False
        assert (out["error"], out["hidden"]) == (NOT_ON, False)
        assert out["again"] == [["/chat/c1/ask", {"text": "second", "preview": "false"}]]
    out = play("ask_after_failed_preview", "0", "off")
    assert out["sent"] == [] and out["checked"] is True
    assert "Preview could not be turned off: it is still on." in out["error"]
    assert out["again"] == [["/chat/c1/ask", {"text": "second", "preview": "true"}]]
    out = play("ask_after_failed_preview", "403")
    assert out["error"] == (
        "Your question was not sent. Onca was restarted: open the new link from the terminal."
    )


def test_attaching_a_file_shows_the_note_that_comes_with_it() -> None:
    attached = "Attached. Re-runs are on from the next question."
    assert play("attach", '{"ok": true}') == attached
    assert play("attach", '{"ok": true, "note": "A note."}') == f"{attached} A note."


def test_preview_ticked_during_a_question_is_sent_at_once() -> None:
    out = play("tick_during_question")
    assert out["calls"][-1] == ["/chat/c1/preview", {"on": "true"}]
    assert (out["before"], out["after"]) == (False, True)


def test_a_stopped_server_is_said_and_cleared_when_it_answers_again() -> None:
    out = play("server_gone")
    assert out["during"] == "Could not reach Onca. Is it still running?"
    assert out["after"] == "" and out["status"].startswith("Answering")


def test_a_restarted_server_is_said() -> None:
    out = play("server_gone", "restarted")
    assert out["after"] == "Onca was restarted: open the new link from the terminal."


def test_a_lost_send_shows_the_request_again() -> None:
    out = play("lost_decision")
    assert out["again"] == {
        "shown": True,
        "note": "why",
        "error": "Your choice did not reach Onca. Please choose again.",
    }
    assert out["decisions"] == [["/job/j/decide", {"send": "true", "pending_id": "p1"}]] * 2
    assert out["shown"] is False and out["error"] == ""


def drawn(run: RunCard) -> list[str]:
    """The lines of a re-run card as the page draws it."""
    lines: list[str] = play("reload", json.dumps([{"runs": [run.model_dump(mode="json")]}]))
    return lines[lines.index(f"Re-run {run.name} (exploratory)") :]


def test_comparison_rerun_card_shows_what_changed(tmp_path: Path) -> None:
    # B has three copies of chr8; a gain now needs one and a half extra copies, so 8q is neutral
    # in both tumours and "only in B" becomes "shared".
    s, _ = compare_session_with_profiles(
        tmp_path,
        [
            tool_response([rerun(tumour="all", chromosomes=["8"], settings=GAIN_15)]),
            text_response(answer_json()),
        ],
    )
    [run] = s.ask("What if a gain needed more copies?").runs
    assert run.diff is not None
    lines = drawn(run)
    assert "Settings changed: arm.gain_offset = 1.5" in lines
    assert run.note and run.note in lines
    verdicts = lines[lines.index("Verdicts changed") : lines.index("Tumour A")]
    [line] = [x for x in verdicts if x.startswith("A-B arm:8q: ")]
    assert re.fullmatch(r"A-B arm:8q: only in \(\w+\) → shared \(\w+\)", line)
    outside = run.diff["verdicts_not_rerun"]
    assert outside > 0
    assert f"{outside} verdict(s) changed only because their finding was not re-run" in verdicts
    a, b = (
        lines[lines.index("Tumour A") : lines.index("Tumour B")],
        lines[lines.index("Tumour B") :],
    )
    assert "arm:8q: gain → neutral" in b and "Calls changed" in b
    assert "Calls changed" not in a


def test_comparison_card_says_when_no_verdict_changed_and_counts_the_unlisted() -> None:
    empty = DiffOut(
        calls_changed=[],
        borderline_changed=[],
        values_moved=[],
        only_in_original=[],
        only_in_rerun=[],
        not_rerun=0,
        more=3,
        note=None,
    ).model_dump()
    diff = {
        "tumours": {"B": empty},
        "verdict_changes": [],
        "more_verdict_changes": 2,
        "verdicts_not_rerun": 0,
    }
    card = RunCard(name="x1", folder=Path("f"), scope="whole genome", settings={}, diff=diff)
    lines = drawn(card)
    assert "No verdict changed among the re-run findings." in lines
    assert "2 more verdict change(s) not listed" in lines
    assert lines[-3:-1] == ["Tumour B", "3 more change(s) not listed"]
