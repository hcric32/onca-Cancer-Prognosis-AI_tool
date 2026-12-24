"""The page scripts static/job.js and static/analysis.js, run by node against a scripted server
(job_page.js). Skipped when node is not installed."""

from __future__ import annotations

import json
import subprocess
from typing import Any

import pytest

from tests.ui.test_chat_page import NODE, ROOT

pytestmark = pytest.mark.skipif(NODE is None, reason="node is not installed")


def play(scenario: str) -> Any:
    """The result of one job_page.js scenario. Paths are relative so any node can read them."""
    assert NODE is not None
    out = subprocess.run(
        [NODE, "tests/ui/job_page.js", "src/onca/ui/static", scenario],
        cwd=ROOT,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=60,
        check=True,
    )
    return json.loads(out.stdout)


def test_notes_are_shown_before_the_analysis_is_opened() -> None:
    out = play("finished_with_notes")
    assert out["at"] == "start"  # the page did not move on by itself
    assert out["list"] == "one\ntwo" and out["status"] == "Finished."
    assert (out["back"], out["href"]) == ("Open the analysis", "/analysis/a")


def test_a_finished_job_without_notes_opens_the_analysis() -> None:
    assert play("finished")["at"] == "/analysis/a"


def test_a_file_over_the_limit_is_not_sent() -> None:
    assert play("file_too_large") == {"error": "The file is larger than 200 MB.", "calls": []}
    assert play("file_at_limit") == {"error": None, "calls": ["/analyse"]}


def test_a_late_reply_does_not_replace_the_finding_opened_last() -> None:
    assert play("late_evidence") == "MYC"
    assert play("late_evidence_error") == "MYC"


def test_the_baseline_stays_with_its_tumour_while_its_label_is_edited() -> None:
    assert play("baseline_follows_its_tumour") == [
        "",  # none at first
        "two",  # chosen
        "tw",
        "",  # no label, so it cannot be offered for the moment
        "m",
        "met",
        "",  # its tumour is not picked any more
        "one",  # another choice
        "",  # and none again
    ]


def test_a_stopped_server_is_said_and_cleared_when_it_answers_again() -> None:
    out = play("server_gone")
    assert out["early"] is None  # one lost reply is not a stopped server
    assert out["during"]["error"] == "Could not reach Onca. Is it still running?"
    assert out["during"]["back"] is None  # the job may still be running
    assert out["after"]["error"] is None and out["after"]["status"] == "Analysing… \n7"


def test_choosing_the_file_again_keeps_the_sample_entered() -> None:
    kept, other, empty = play("kept_sample")
    assert kept == {"sample": "T2", "picker": "T2", "said": None}
    assert (other["sample"], other["picker"]) == ("T1", "T1")
    assert other["said"] == (
        "This file has no sample named T9. The sample is now T1: check it, and the purity and "
        "ploidy, before you analyse."
    )
    assert empty == {"sample": "T1", "picker": "T1", "said": None}
