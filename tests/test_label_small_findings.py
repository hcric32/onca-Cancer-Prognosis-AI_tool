"""The last small findings of the label split reviews: an old analysis without arm events keeps old
words, the evolution map's key follows the age of what it shows, and a re-run does not rename the
results it leaves unchanged."""

from __future__ import annotations

from pathlib import Path

from onca.agent.model import text_response, tool_response
from onca.evolution.departures import Departures, PathPlacement
from onca.evolution.display import (
    PASSED_CHECK,
    WAS_VALIDATED,
    differs_summary,
    is_old_reading,
    placement_lines,
)
from onca.evolution.reading import EvolutionReading
from onca.figures.charts import _FADED, _OLD_FADED, map_key
from onca.results import AnalysisResults
from tests.agent.support import answer_json, make_results_and_bundle
from tests.agent.test_reruns import amp6_session, rerun, setting
from tests.evidence.test_two_labels import _as_saved_before
from tests.evolution.test_display import placed
from tests.evolution_helpers import ev, labelled


def _no_arm_events() -> EvolutionReading:
    """A placed tumour whose arms were called and carry no event."""
    common = PathPlacement.model_validate(
        {
            "event_id": "8q_gain",
            "kind": "gain",
            "prevalence": 0.5,
            "type_tier": "before",
            "fraction": 0.8,
            "ci_low": 0.7,
            "ci_high": 0.9,
            "n_timed": 50,
            "status": "lacks",
        }
    )
    departures = Departures(
        cancer_type="LUAD",
        n_doubled=100,
        paths_version="1",
        timing_unlike=[],
        uncommon=[],
        matches=[],
        path_events=[common],
        type_gain_timing=[],
    )
    return placed(events=[], next_events=[], departures=departures)


def _read_back(results: AnalysisResults, reading: EvolutionReading) -> EvolutionReading:
    """The reading as it comes out of a saved results file."""
    saved = results.model_copy(update={"evolution": reading}).model_dump_json()
    assert "old_analysis" not in saved
    evolution = AnalysisResults.model_validate_json(saved).evolution
    assert evolution is not None
    return evolution


def test_an_old_analysis_without_arm_events_keeps_old_words() -> None:
    results, bundle = make_results_and_bundle()
    old_results, _ = _as_saved_before(results, bundle)
    old = _read_back(old_results, _no_arm_events())
    new = _read_back(results, _no_arm_events())
    assert is_old_reading(old) and not is_old_reading(new)
    assert WAS_VALIDATED in (differs_summary(old) or "")
    assert PASSED_CHECK in (differs_summary(new) or "")
    assert "gains (not validated)" in placement_lines(old)[0]
    assert "(timing: independent evidence: not tested)" in placement_lines(new)[0]


def test_arm_events_decide_the_age_when_there_are_any() -> None:
    results, bundle = make_results_and_bundle()
    old_results, _ = _as_saved_before(results, bundle)
    assert not is_old_reading(_read_back(old_results, placed(events=[labelled(ev("8q_gain"))])))
    assert is_old_reading(_read_back(results, placed(events=[ev("8q_gain")])))


def test_the_map_key_says_what_faded_means_for_old_new_and_mixed_readings() -> None:
    old, new = placed(events=[ev("8q_gain")]), placed(events=[labelled(ev("8q_gain"))])
    assert f"faded: {_OLD_FADED};" in map_key([old])
    assert f"faded: {_FADED};" in map_key([new])
    assert f"faded: {_FADED} (in an older analysis, {_OLD_FADED});" in map_key([old, new])


def test_a_rerun_does_not_rename_the_results_it_leaves_unchanged(tmp_path: Path) -> None:
    s, _ = amp6_session(
        tmp_path,
        [
            tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])]),
            text_response(answer_json()),
        ],
    )
    before = dict(s.ref_status)
    s.ask("go")
    assert list(s.runs) == ["x1"]
    assert {k: s.ref_status[k] for k in before} == before
    added = [x.name for k, x in s.ref_status.items() if k not in before]
    assert any(n.startswith("x1: ") for n in added)  # what did change is named after the re-run
