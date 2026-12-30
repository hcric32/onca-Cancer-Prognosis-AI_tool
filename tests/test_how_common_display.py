"""The words of the comparison with non-doubled TCGA tumours, on every surface."""

from __future__ import annotations

import re
from typing import get_args

import pytest

from onca.agent.grounding import POLICY
from onca.agent.report import document_markdown, render_html, report_document
from onca.figures import charts
from onca.how_common import ArmShare, HowCommon, Status
from onca.how_common_display import (
    CLI_LINE,
    HEADING,
    INTRO,
    NOT_RUN,
    markdown,
    notes,
    section,
    table_rows,
)
from onca.type_panel_compute import ArmBar
from onca.validation_wording import label_words
from tests.evolution.test_display import _report as _empty_report
from tests.helpers import any_bundle
from tests.test_how_common import GAIN, LOSS, analyse, profile_with

SHOWN = analyse(profile_with({"1q": GAIN, "17p": LOSS}))
DOUBLED = analyse(profile_with({}, base=(4.0, 2.0, 2.0)))
NEVER = re.compile(r"\b(usual\w*|rare\w*|expected|likel\w+|driver|early|late|before|after)\b", re.I)


def _h(**kw: object) -> HowCommon:
    base = {"status": "shown", "version": "t", "cancer_type": "LIHC", "n": 198, "no_change": 5}
    return HowCommon.model_validate(base | {"absolute_known": 4533, "absolute_doubled": 357} | kw)


def _share(**kw: object) -> ArmShare:
    base = {"arm": "1q", "change": "gain", "copies": 3.0, "k": 133, "n": 198}
    return ArmShare.model_validate(base | kw)


def test_the_row_of_the_approved_example() -> None:
    assert table_rows(_h(rows=[_share()])) == [
        {"change": "1q gain", "copies": "3.0", "share": "67% (133 of 198; 60-73%)", "note": ""}
    ]


def test_never_seen_and_a_call_that_differs() -> None:
    row = table_rows(_h(rows=[_share(k=0, onca_call="not_called")]))[0]
    assert row["share"] == "not seen in 198 tumours"
    assert row["note"] == (
        "Onca's arm call differs: not called (neither gain nor loss covers 80% of the arm)"
    )


def test_the_approved_sentences_are_each_there_once() -> None:
    text = "\n".join(markdown(SHOWN))
    for sentence in (
        f"### {HEADING} LIHC tumours",
        "Copy number alone can't show the order of these changes.",
        "how many TCGA tumours have each change. They do not say when it happened, whether it "
        "drove this tumour, or how the tumour will behave.",
        "Share of TCGA tumours with it",
        "at least 0.5 above or below 2. Most of the arm may be unchanged",
        "5 of the 198 tumours have no arm change by this rule.",
        "TCGA types can mix subtypes with different arm changes.",
        "not errors in copy number or doubling calls",
        "ABSOLUTE calls about 8% doubled; they are still counted.",
        "Compared with 198 TCGA LIHC tumours that Onca calls not doubled",
        "| 1q gain | 3.0 | 67% (133 of 198; 60-73%) |",
        "independent evidence: not tested",
    ):
        assert text.count(sentence) == 1, sentence


def test_arms_the_table_leaves_out_are_named() -> None:
    text = " ".join(notes(_h(rows=[_share()], only_onca_call=["16p loss"], not_covered=["9p"])))
    assert "16p loss" in text and "9p" in text


def _texts() -> dict[str, str]:
    out = {s: "\n".join(section(_h(status=s))) for s in get_args(Status) if s != "doubled"}
    return out | {"none": NOT_RUN}


def test_every_status_has_its_own_words() -> None:
    texts = _texts()
    assert all(texts.values()) and len(set(texts.values())) == len(texts)
    assert section(_h(status="doubled")) == []
    small = "\n".join(section(_h(status="small_type", n=23)))
    assert "23" in small and "40" in small


@pytest.mark.parametrize("status", [s for s in _texts()])
def test_no_wording_reads_as_order_prediction_or_outlook(status: str) -> None:
    text = _texts()[status].replace(INTRO, "").replace("before this", "")
    assert POLICY.search(text) is None and NEVER.search(text) is None, text


def test_doubled_and_old_analyses() -> None:
    assert markdown(DOUBLED) == []
    assert NOT_RUN in "\n".join(markdown(SHOWN.model_copy(update={"how_common": None})))
    assert markdown(DOUBLED.model_copy(update={"how_common": None})) == []
    assert markdown(SHOWN.model_copy(update={"how_common": None, "evolution": None})) == []


def test_the_whole_report_holds_it_only_without_doubling() -> None:
    for results, times in ((SHOWN, 1), (DOUBLED, 0)):
        doc = report_document(_empty_report(), results, any_bundle())
        for text in (document_markdown(doc), render_html(doc)):
            assert text.count(f"{HEADING} LIHC tumours") == times


def test_it_is_counted_and_not_independently_tested() -> None:
    assert label_words("how_common") == (
        "calculated correctly: yes; independent evidence: not tested"
    )


def test_command_line_has_one_line(capsys: pytest.CaptureFixture[str]) -> None:
    from onca.cli import _report

    _report(SHOWN, False)
    assert capsys.readouterr().out.count(CLI_LINE) == 1
    _report(DOUBLED, False)
    assert CLI_LINE not in capsys.readouterr().out


def test_figure_7_says_which_tumours_its_shares_cover() -> None:
    assert "all tumours, doubled or not" in charts.type_shade_note("LIHC")
    panel = SHOWN.type_panel
    assert panel is not None
    bar = ArmBar.model_validate(
        {"arm": "1q", "chromosome": "1", "delta": 1.0, "state": "gain", "loh": False}
        | {"type_gain": 0.7, "type_loss": 0.1, "type_n": 355}
    )
    rows = charts.arm_bar_rows(panel.model_copy(update={"arms": [bar]}), {"1"})
    assert "all tumours, doubled or not" in str(rows[0])
