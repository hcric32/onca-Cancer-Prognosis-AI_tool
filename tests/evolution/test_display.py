"""The evolution reading shows in the report, caveats, CLI output and display helpers."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from onca import cli
from onca.agent.grounding import RULESET_VERSION
from onca.agent.report import Report, deterministic_caveats, render_markdown
from onca.evidence.build import run_analysis_with_evidence
from onca.evolution.display import (
    DRAFT_NOTE,
    DRIVERS_NOTE,
    GAIN_TIMING_CAVEAT,
    NOT_RUN_TEXT,
    QC_NOTE,
    RESEARCH_LINE,
    event_name,
    evidence_table_rows,
    evolution_line,
    evolution_markdown,
    evolution_notes,
    gain_timing_note,
    next_event_rows,
)
from onca.evolution.model import PathEvent
from onca.evolution.paths import NextEvent
from onca.evolution.reading import EvolutionReading
from onca.results import AnalysisResults
from onca.tools.registry import default_tools
from tests.evolution.helpers import patch_luad_path
from tests.evolution.test_reading import doubled_with_17p_loss, undoubled
from tests.evolution_helpers import labelled
from tests.helpers import any_bundle

OLD_RESULTS = Path(__file__).parents[1] / "data" / "results_pre_qc.json"


def _report() -> Report:
    return Report(
        claims=[],
        removed=[],
        caveats=[],
        methods="Methods text.",
        model="fake",
        audit_ids=[],
        ruleset_version=RULESET_VERSION,
        generated_at="2026-01-01T00:00:00+00:00",
        evidence_sha256="0" * 64,
    )


def _ev(i: str, kind: str, label: str, validated: bool, reason: str | None = None) -> PathEvent:
    return PathEvent.model_validate(
        {
            "event_id": i,
            "kind": kind,
            "label": label,
            "reason": reason,
            "validated": validated,
            "counts": validated and label != "ambiguous",
        }
    )


def placed(**kw: object) -> EvolutionReading:
    base: dict[str, object] = {
        "status": "placed",
        "message": "",
        "cancer_type": "LUAD",
        "events": [
            _ev("17p_loss", "loss", "before", False),
            _ev("9p_loh", "loh", "after", True),
            _ev("1q_gain", "gain", "ambiguous", True, "gain size fits either side"),
            _ev("MYC_amp", "amplification", "present", True),
        ],
        "before_tier": [],
        "after_tier": [],
        "next_events": [NextEvent(event_id="9p_loh", fraction=0.42, n=17)],
        "next_events_exploratory": True,
        "context": ["TP53 loss is common before doubling in LUAD."],
        "qc_unreliable": False,
        "draft": True,
        "paths_version": "1",
        "registry_version": "1",
    }
    return EvolutionReading.model_validate({**base, **kw})


def _results(profile, cancer_type="LUAD") -> AnalysisResults:
    results, _ = run_analysis_with_evidence(
        profile, default_tools(), cancer_type=cancer_type, sensitivity=False, bundle=False
    )
    return results


def _old() -> AnalysisResults:
    return AnalysisResults.model_validate(json.loads(OLD_RESULTS.read_text(encoding="utf-8")))


def test_event_names():
    assert event_name("17p_loss") == "17p loss"
    assert event_name("MYC_amp") == "MYC amplification"
    assert event_name("9p_loh") == "9p LOH"


def test_evolution_lines():
    assert evolution_line(None) == f"Evolution path: {NOT_RUN_TEXT}"
    # only validated events that count are tallied: 9p LOH (after) here
    assert evolution_line(placed()) == (
        "Evolution path: placed on the TCGA LUAD path "
        "(1 of its 4 events counts: its timing was marked validated when the analysis was saved)"
    )
    r = placed(status="no_doubling", message="no doubling detected.")
    assert evolution_line(r) == "Evolution path: no doubling detected."


def test_unavailable_message_not_prefixed_twice():
    msg = "Evolution path not available: no doubling detected."
    r = placed(status="no_doubling", message=msg)
    assert evolution_line(r) == msg
    assert "Evolution path: Evolution path" not in " ".join(evolution_markdown(r))


def test_line_says_not_placed_when_no_event_counts():
    # EVO-7 and the 2026-12-24 decision: nothing counts, so the tumour has no place on the path;
    # ambiguous events are not "timed events", and the command line shows no events "below".
    old = _ev("17p_loss", "loss", "before", False)
    unvalidated = labelled(old)
    ambiguous = labelled(_ev("1q_gain", "gain", "ambiguous", False))
    start = "Evolution path: compared with the TCGA LUAD path but not placed on it "
    assert evolution_line(placed(events=[unvalidated, ambiguous])) == (
        start + "(none of its 2 events has timing of a kind that has passed an independent check)"
    )
    assert evolution_line(placed(events=[ambiguous])) == (
        start + "(its 1 event does not have timing of a kind that has passed an independent check)"
    )
    assert evolution_line(placed(events=[])) == start + "(no events called)"
    # Saved before the labels: the old words, though nothing counts.
    assert evolution_line(placed(events=[old])) == (
        start + "(its 1 event does not have timing marked validated when the analysis was saved)"
    )


def test_line_counts_more_than_one_event():
    r = placed(events=[_ev(f"{a}_loh", "loh", "before", True) for a in ("3p", "9p", "17p")])
    assert evolution_line(r) == (
        "Evolution path: placed on the TCGA LUAD path "
        "(3 of its 3 events count: their timing was marked validated when the analysis was saved)"
    )


def test_table_rows_badges_and_note():
    rows = evidence_table_rows(placed())
    assert [r["badge"] for r in rows] == ["not validated", "validated", "ambiguous", "validated"]
    assert [r["vs_doubling"] for r in rows] == [
        "before doubling",
        "after doubling",
        "ambiguous",
        "present",
    ]
    assert rows[2]["note"] == "gain size fits either side"
    assert evidence_table_rows(None) == []


def test_next_event_rows_exploratory_badge():
    rows = next_event_rows(placed())
    assert rows == [{"event": "9p LOH", "percent": 42.0, "n": 17, "badge": "exploratory"}]
    assert next_event_rows(placed(next_events_exploratory=False))[0]["badge"] == ""


def test_markdown_notes_and_single_research_line():
    md = "\n".join(evolution_markdown(placed(qc_unreliable=True)))
    assert DRAFT_NOTE in md and QC_NOTE in md
    assert md.count(RESEARCH_LINE) == 1
    assert "TP53 loss is common" in md
    clean = "\n".join(evolution_markdown(placed(draft=False)))
    assert DRAFT_NOTE not in clean and QC_NOTE not in clean


def test_report_section_follows_genome_state(monkeypatch: pytest.MonkeyPatch):
    patch_luad_path(monkeypatch)
    results = _results(doubled_with_17p_loss())
    assert results.evolution is not None and results.evolution.status == "placed"
    md = render_markdown(_report(), results, any_bundle())
    order = ["## Summary", "## Findings by genome location", "## Evolution path"]
    order += ["## Comparison with TCGA", "## Input quality"]
    assert [md.index(h) for h in order] == sorted(md.index(h) for h in order)
    section = md.split("## Evolution path\n")[1].split("\n## ")[0]
    assert evolution_line(results.evolution) in section
    assert "17p loss" in section and "| Event |" in section
    assert section.count(RESEARCH_LINE) == 1
    assert not results.evolution.draft and DRAFT_NOTE not in section
    assert results.evolution.next_events and "exploratory" in section


def test_report_for_undoubled_and_pre_stage():
    md = render_markdown(_report(), _results(undoubled()), any_bundle())
    section = md.split("## Evolution path\n")[1].split("\n## ")[0]
    assert "no doubling detected" in section and "| Event |" not in section
    assert NOT_RUN_TEXT in render_markdown(_report(), _old(), any_bundle())


def test_caveats_carry_the_evolution_sentences(monkeypatch: pytest.MonkeyPatch):
    patch_luad_path(monkeypatch)
    results = _results(doubled_with_17p_loss())
    caveats = deterministic_caveats(results)
    assert evolution_line(results.evolution) in caveats
    assert RESEARCH_LINE in caveats
    assert any(c.startswith("17p loss: before doubling") for c in caveats)
    assert f"Evolution path: {NOT_RUN_TEXT}" in deterministic_caveats(_old())


def test_cli_prints_evolution_line_and_notes(capsys: pytest.CaptureFixture[str]):
    results = _results(doubled_with_17p_loss())
    assert results.evolution is not None and not results.evolution.draft
    cli._report(results, False)
    out = capsys.readouterr().out
    assert evolution_line(results.evolution) in out and DRAFT_NOTE not in out
    assert QC_NOTE not in out
    flagged = results.model_copy(
        update={"evolution": results.evolution.model_copy(update={"qc_unreliable": True})}
    )
    cli._report(flagged, False)
    assert QC_NOTE in capsys.readouterr().out


def test_markdown_escapes_pipes():
    ev = placed(events=[_ev("1q_gain", "gain", "ambiguous", True, "either | or")], next_events=[])
    md = "\n".join(evolution_markdown(ev))
    assert "either \\| or" in md


def test_cohort_n_comes_from_the_reading(monkeypatch: pytest.MonkeyPatch):
    from onca.evolution import display as display_mod
    from onca.evolution.display import cohort_text
    from onca.evolution.paths import EvolutionPaths

    base = display_mod.load_evolution_paths()
    other = EvolutionPaths.model_validate({**base.model_dump(), "version": "other", "paths": {}})
    monkeypatch.setattr(display_mod, "load_evolution_paths", lambda: other)
    assert cohort_text(placed()) == "TCGA LUAD, n = 17"
    assert cohort_text(placed(next_events=[], paths_version="old")) == "TCGA LUAD"


def test_drivers_not_yet_added_note(monkeypatch: pytest.MonkeyPatch):
    from onca.evolution import display as display_mod

    # Driver amplifications are deferred this stage (Harry, 2026-11-21): say so plainly.
    assert "\n".join(evolution_markdown(placed())).count(DRIVERS_NOTE) == 1
    assert DRIVERS_NOTE not in evolution_notes(placed(status="no_doubling"))
    reg = display_mod.load_evolution_registry().model_copy(
        update={"driver_amplifications": {"LUAD": ["EGFR"]}}
    )
    monkeypatch.setattr(display_mod, "load_evolution_registry", lambda: reg)
    assert DRIVERS_NOTE not in evolution_notes(placed())


UNTESTED = "outside the allele states the timing check tested (major copy number 3-4)"


def test_badge_caveat_for_gains_outside_the_tested_states():
    from onca.evolution.display import label_validated

    tested = _ev("8q_gain", "gain", "after", True)
    untested = _ev("5p_gain", "gain", "after", True, UNTESTED)
    unvalidated = _ev("5p_gain", "gain", "after", False, UNTESTED)
    rows = evidence_table_rows(placed(events=[tested, untested, unvalidated]))
    assert [r["badge"] for r in rows] == ["validated", "untested allele state", "not validated"]
    assert rows[1]["note"] == UNTESTED
    assert untested.counts is True  # still labelled and counted
    assert label_validated(tested) and not label_validated(untested)


def test_ambiguous_unvalidated_badge_says_not_validated():
    rows = evidence_table_rows(
        placed(
            events=[
                _ev("17p_loss", "loss", "ambiguous", False, "x"),
                _ev("9p_loh", "loh", "ambiguous", False, "y"),
                _ev("1q_gain", "gain", "ambiguous", True, "z"),
            ]
        )
    )
    assert [r["badge"] for r in rows] == [
        "ambiguous; not validated",
        "ambiguous; not validated",
        "ambiguous",
    ]


def test_next_events_wording_is_prevalence_not_prediction():
    md = "\n".join(evolution_markdown(placed()))
    assert "Likely next" not in md and "comparable" not in md
    # EVO-5: only events clearly timed after doubling in the type are listed.
    assert (
        "Events that this tumour lacks and that doubled TCGA LUAD tumours have, clearly "
        "timed after doubling there, most common first (exploratory):"
    ) in md
    assert "- 9p LOH: 42% of 17 doubled TCGA LUAD tumours (exploratory)" in md


def test_gain_timing_caveat_sits_under_the_table_only():
    # Harry's scope (2026-12-03) and wording (2026-12-30): one note under the evolution table when
    # the table shows a gain timed before or after doubling; not among the general notes, so the
    # command line, comparisons and figures do not repeat it.
    assert GAIN_TIMING_CAVEAT == (
        "Gain timing assumes the simplest order of events, and another order may be the true one. "
        "GRITIC, a program that also weighs other orders, gave the same answer for 67% of the 348 "
        "gains in PCAWG whole genomes that both could place; chance alone would give the same "
        "answer for about half of them. This comparison is not one of the recorded checks behind "
        "the label."
    )
    timed = placed(events=[*placed().events, _ev("8q_gain", "gain", "before", True)])
    assert gain_timing_note(timed) == GAIN_TIMING_CAVEAT
    assert GAIN_TIMING_CAVEAT not in evolution_notes(timed)
    lines = evolution_markdown(timed)
    assert "\n".join(lines).count(GAIN_TIMING_CAVEAT) == 1
    last_row = max(i for i, x in enumerate(lines) if x.startswith("| "))
    assert lines[last_row + 2] == f"Note: {GAIN_TIMING_CAVEAT}"  # right under the table
    untested = placed(events=[_ev("3q_gain", "gain", "after", True, "outside the tested states")])
    assert gain_timing_note(untested) == GAIN_TIMING_CAVEAT
    # no gain with a before/after label (only an ambiguous gain, losses, LOH): no note
    assert gain_timing_note(placed()) is None
    assert GAIN_TIMING_CAVEAT not in "\n".join(evolution_markdown(placed()))
    assert gain_timing_note(None) is None


def test_departure_list_heading_when_counts_validated_only():
    from onca.evolution.display import (
        DEPARTURES_LIST_HEADING,
        OLD_DEPARTURES_LIST_HEADING,
        departure_rows,
        differs_markdown,
        differs_summary,
    )
    from tests.evolution.test_display_departures import _reading
    from tests.evolution_helpers import labelled

    r = _reading()
    assert departure_rows(
        r
    ) and "(counting only events with timing marked validated when the analysis was saved)" in (
        differs_summary(r) or ""
    )
    md = differs_markdown(r)
    assert OLD_DEPARTURES_LIST_HEADING in md and "Timing unlike its type:" not in md
    new = r.model_copy(update={"events": [labelled(e) for e in r.events]})
    assert DEPARTURES_LIST_HEADING in differs_markdown(new)
