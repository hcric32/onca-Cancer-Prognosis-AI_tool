from __future__ import annotations

import pytest

from onca import cli
from onca.evolution.departures import (
    Departures,
    PathPlacement,
    TimingDeparture,
    UncommonEvent,
)
from onca.evolution.display import (
    DIFFERS_UNAVAILABLE,
    departure_rows,
    differs_cli_line,
    differs_heading,
    differs_markdown,
    differs_summary,
    evolution_markdown,
    matches_line,
    placement_lines,
    prevalence_text,
    tier_text,
    uncommon_rows,
)
from onca.evolution.labels import UNTESTED_STATE
from onca.evolution.reading import EvolutionReading
from tests.evolution.test_display import _ev, _results, placed
from tests.evolution.test_reading import doubled_with_17p_loss


def _dep(**kw: object) -> Departures:
    base: dict[str, object] = {
        "cancer_type": "STAD",
        "n_doubled": 219,
        "paths_version": "1",
        "timing_unlike": [
            TimingDeparture(
                event_id="8q_gain",
                kind="gain",
                label="before",
                type_tier="after",
                fraction=0.82,
                ci_low=0.69,
                ci_high=0.90,
                n_timed=50,
            ),
            TimingDeparture(
                event_id="17p_loss",
                kind="loss",
                label="after",
                type_tier="before",
                fraction=0.7,
                ci_low=0.55,
                ci_high=0.8,
                n_timed=40,
            ),
        ],
        "uncommon": [
            UncommonEvent(
                event_id="3q_gain", kind="gain", prevalence=0.06, n_with_event=13, in_path=True
            ),
            UncommonEvent(
                event_id="MYC_amp",
                kind="amplification",
                prevalence=0.0,
                n_with_event=0,
                in_path=False,
            ),
        ],
        "matches": ["7p_gain", "7q_gain", "13q_loss"],
        "path_events": [
            PathPlacement(
                event_id=f"{a}_gain",
                kind="gain",
                type_tier="after",
                prevalence=0.3,
                fraction=0.8,
                ci_low=0.7,
                ci_high=0.9,
                n_timed=40,
                status="same_side" if a in ("7p", "7q") else "lacks",
            )
            for a in ("7p", "7q", "13q")
        ]
        + [
            PathPlacement(
                event_id="17p_loss",
                kind="loss",
                type_tier="before",
                prevalence=0.5,
                fraction=0.8,
                ci_low=0.7,
                ci_high=0.9,
                n_timed=40,
                status="lacks",
            ),
            PathPlacement(
                event_id="4q_gain",
                kind="gain",
                type_tier="before",
                prevalence=0.05,
                fraction=0.8,
                ci_low=0.7,
                ci_high=0.9,
                n_timed=40,
                status="lacks",
            ),
        ],
        "type_gain_timing": [],
    }
    base.update(kw)
    return Departures.model_validate(base)


def _reading() -> EvolutionReading:
    events = [
        _ev("8q_gain", "gain", "before", True),
        _ev("17p_loss", "loss", "after", False),
        _ev("3q_gain", "gain", "after", True, UNTESTED_STATE),
        _ev("MYC_amp", "amplification", "present", True),
        _ev("7p_gain", "gain", "after", True),
        _ev("7q_gain", "gain", "after", True),
        _ev("13q_loss", "loss", "before", False),
    ]
    return placed(events=events, departures=_dep())


def test_summary_counts_validated_events_only():
    # 8q gain validated; 17p loss not; 3q gain untested state; MYC amp validated -> 1 uncommon
    assert differs_summary(_reading()) == (
        "1 timing departure, 1 uncommon event (validated events only)"
    )
    r = placed(
        events=[
            _ev("8q_gain", "gain", "before", True),
            _ev("17p_loss", "loss", "after", False),
            _ev("3q_gain", "gain", "after", True, UNTESTED_STATE),
        ],
        departures=_dep(
            uncommon=[
                UncommonEvent(
                    event_id="3q_gain", kind="gain", prevalence=0.06, n_with_event=1, in_path=True
                )
            ]
        ),
    )
    assert differs_summary(r) == "1 timing departure, 0 uncommon events (validated events only)"


def test_heading():
    assert differs_heading(_reading()) == (
        "How this tumour differs from doubled TCGA STAD (n = 219)"
    )


def test_tier_text_whole_percent_and_n():
    assert tier_text(0.8051948, 0.7031, 0.8782, 77, "after") == "after in 81% (70-88%, n = 77)"


def test_prevalence_text():
    r = _reading()
    a, b = r.departures.uncommon  # type: ignore[union-attr]
    assert prevalence_text(a, r) == "in 6% of 219 doubled TCGA STAD tumours"
    assert prevalence_text(b, r) == "not seen in doubled TCGA STAD tumours"


def test_rows_carry_the_events_badges():
    r = _reading()
    assert [x["badge"] for x in departure_rows(r)] == ["validated", "not validated"]
    assert [x["badge"] for x in uncommon_rows(r)] == ["untested allele state", "validated"]
    assert departure_rows(r)[0]["type_text"] == "after in 82% (69-90%, n = 50)"
    assert departure_rows(r)[0]["this_tumour"] == "before doubling"


def test_matches_line_groups_by_label():
    assert matches_line(_reading()) == (
        "Matches its type: 7p gain, 7q gain (after doubling); 13q loss (before doubling)"
    )
    assert matches_line(placed(departures=_dep(matches=[]))) is None


def test_placement_lines():
    assert placement_lines(_reading()) == [
        "Of STAD's common after-doubling gains, this tumour has 2 of 3 (7p, 7q).",
        "Of STAD's common before-doubling losses (not validated), this tumour has 0 of 1.",
    ]


def test_markdown_order_heading_before_table():
    r = _reading()
    md = evolution_markdown(r)
    i = md.index(f"### {differs_heading(r)}")
    assert i < next(j for j, x in enumerate(md) if x.startswith("| Event"))
    assert "Timing unlike its type:" in md and "Uncommon in its type:" in md


def test_old_reading_loads_and_says_unavailable():
    assert DIFFERS_UNAVAILABLE in "\n".join(evolution_markdown(placed()))  # departures None


def test_display_without_departures():
    r = placed(status="labels_only", message="Cancer-type path not available: x")
    assert differs_heading(r) is None and differs_markdown(r) == []
    assert differs_cli_line(r) is None
    assert DIFFERS_UNAVAILABLE not in "\n".join(evolution_markdown(r))


def test_cli_prints_differs_line(capsys: pytest.CaptureFixture[str]):
    results = _results(doubled_with_17p_loss())
    assert results.evolution is not None
    r = _reading()
    flagged = results.model_copy(update={"evolution": r})
    cli._report(flagged, False)
    out = capsys.readouterr().out
    assert "Differs from TCGA STAD: 1 timing departure, 1 uncommon event" in out
