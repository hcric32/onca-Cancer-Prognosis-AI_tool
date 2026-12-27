"""Comparisons show each tumour's evolution-path position and events the baseline lacks."""

import json
from dataclasses import replace
from pathlib import Path

from onca.compare.output import (
    build_comparison,
    comparison_tables,
    read_comparison,
    summary_text,
    write_comparison,
)
from onca.compare.tumourset import Tumour, TumourSet, load_tumour_set
from onca.evolution.display import (
    DIFFERS_UNAVAILABLE,
    DRIVERS_NOTE,
    NOT_RUN_TEXT,
    RESEARCH_LINE,
    evolution_line,
)
from onca.evolution.model import PathEvent
from onca.evolution.reading import EvolutionReading
from tests.compare.helpers import analysed

PARAMS = {"compare.region_overlap": 0.5}


def _event(event_id: str, kind: str, label: str, counts: bool = True) -> PathEvent:
    return PathEvent(
        event_id=event_id,
        kind=kind,  # type: ignore[arg-type]
        label=label,  # type: ignore[arg-type]
        reason=None,
        validated=counts,
        counts=counts,
    )


def _reading(*events: PathEvent) -> EvolutionReading:
    return EvolutionReading(
        status="placed",
        message="",
        cancer_type="LUAD",
        events=list(events),
        before_tier=[],
        after_tier=[],
        next_events=[],
        next_events_exploratory=False,
        context=[],
        qc_unreliable=False,
        draft=False,
        paths_version="t",
        registry_version="t",
    )


def _tumours(
    tmp_path: Path, ra: EvolutionReading | None, rb: EvolutionReading | None
) -> tuple[Tumour, Tumour]:
    ts = load_tumour_set(
        [("A", analysed(tmp_path, "A")), ("B", analysed(tmp_path, "B"))], "A", True
    )
    a, b = ts.tumours
    return (
        replace(a, results=a.results.model_copy(update={"evolution": ra})),
        replace(b, results=b.results.model_copy(update={"evolution": rb})),
    )


A_READ = _reading(_event("17p_loss", "loss", "before"), _event("8q_gain", "gain", "after", False))
B_READ = _reading(
    _event("17p_loss", "loss", "before"),
    _event("8q_gain", "gain", "after", False),
    _event("9p_loh", "loh", "after"),
    _event("MYC_amp", "amplification", "present"),
)


def test_two_placed_tumours_give_lines_and_gained(tmp_path: Path) -> None:
    assert (
        "(1 of its 2 events has well-supported before/after timing and counts)"
        in evolution_line(A_READ)
    )
    a, b = _tumours(tmp_path, A_READ, B_READ)
    cf = build_comparison(TumourSet((a, b), "A", True), PARAMS)
    assert cf.evolution == [
        "A: " + evolution_line(A_READ),
        f"A: Note: {DRIVERS_NOTE}",
        f"A: {DIFFERS_UNAVAILABLE}",
        "B: " + evolution_line(B_READ),
        f"B: Note: {DRIVERS_NOTE}",
        f"B: {DIFFERS_UNAVAILABLE}",
        "Well-supported timed events in B and not in A: 9p LOH, MYC amplification",
        "Shared timed events: 17p loss before doubling (A, B); "
        "8q gain after doubling (A, B) (not validated)",
        "Shared departures: none",
        RESEARCH_LINE,
    ]
    assert (
        "Well-supported timed events in B and not in A: 9p LOH, MYC amplification"
        in summary_text(cf)
    )


def test_gained_none_when_nothing_new(tmp_path: Path) -> None:
    a, b = _tumours(tmp_path, B_READ, A_READ)
    cf = build_comparison(TumourSet((a, b), "A", True), PARAMS)
    assert "Well-supported timed events in B and not in A: none" in cf.evolution


def test_gained_says_nothing_counted_when_later_tumour_has_no_counted_events(
    tmp_path: Path,
) -> None:
    uncounted = _reading(_event("8q_gain", "gain", "after", False))
    a, b = _tumours(tmp_path, A_READ, uncounted)
    cf = build_comparison(TumourSet((a, b), "A", True), PARAMS)
    assert _gained(cf.evolution) == [
        "Well-supported timed events in B and not in A: "
        "not assessed (no timed event in B is well supported)"
    ]


def test_pre_stage_tumour_says_not_run_and_has_no_gained(tmp_path: Path) -> None:
    a, b = _tumours(tmp_path, A_READ, None)
    cf = build_comparison(TumourSet((a, b), "A", True), PARAMS)
    assert f"B: Evolution path: {NOT_RUN_TEXT}" in cf.evolution
    assert not any(x.startswith("Well-supported timed events in ") for x in cf.evolution)
    assert cf.evolution[-1] == RESEARCH_LINE
    a, b = _tumours(tmp_path, None, None)
    cf = build_comparison(TumourSet((a, b), "A", True), PARAMS)
    assert cf.evolution == [
        f"A: Evolution path: {NOT_RUN_TEXT}",
        f"B: Evolution path: {NOT_RUN_TEXT}",
    ]


def test_no_baseline_omits_gained(tmp_path: Path) -> None:
    a, b = _tumours(tmp_path, A_READ, B_READ)
    cf = build_comparison(TumourSet((a, b), None, True), PARAMS)
    assert len(cf.evolution) == 9 and not any(
        x.startswith("Well-supported timed events in ") for x in cf.evolution
    )


def test_old_comparison_without_evolution_loads(tmp_path: Path) -> None:
    a, b = _tumours(tmp_path, A_READ, B_READ)
    ts = TumourSet((a, b), "A", True)
    cf = build_comparison(ts, PARAMS)
    path = write_comparison(cf, comparison_tables(cf, ts), tmp_path / "cmp")
    data = json.loads(path.read_text(encoding="utf-8"))
    del data["evolution"]
    path.write_text(json.dumps(data), encoding="utf-8")
    old = read_comparison(path)
    assert old.evolution == []
    assert "Evolution path" not in summary_text(old)


def _gained(lines: list[str]) -> list[str]:
    return [x for x in lines if x.startswith("Well-supported timed events in ")]


def test_unrelated_tumours_have_no_gained_line(tmp_path: Path) -> None:
    a, b = _tumours(tmp_path, A_READ, B_READ)
    cf = build_comparison(TumourSet((a, b), "A", False), PARAMS)
    assert _gained(cf.evolution) == []


def test_no_doubling_baseline_has_no_gained_line(tmp_path: Path) -> None:
    undoubled = _reading().model_copy(
        update={"status": "no_doubling", "message": "Evolution path not available: no doubling."}
    )
    a, b = _tumours(tmp_path, undoubled, B_READ)
    cf = build_comparison(TumourSet((a, b), "A", True), PARAMS)
    assert _gained(cf.evolution) == []
    a, b = _tumours(tmp_path, A_READ, undoubled)
    cf = build_comparison(TumourSet((a, b), "A", True), PARAMS)
    assert _gained(cf.evolution) == []


def test_baseline_without_reading_has_no_gained_line(tmp_path: Path) -> None:
    a, b = _tumours(tmp_path, None, B_READ)
    cf = build_comparison(TumourSet((a, b), "A", True), PARAMS)
    assert _gained(cf.evolution) == []


def test_event_ambiguous_in_baseline_is_not_gained(tmp_path: Path) -> None:
    base = _reading(_event("9p_loh", "loh", "ambiguous", False))
    a, b = _tumours(tmp_path, base, B_READ)
    cf = build_comparison(TumourSet((a, b), "A", True), PARAMS)
    assert _gained(cf.evolution) == [
        "Well-supported timed events in B and not in A: 17p loss, MYC amplification"
    ]


def test_labels_only_readings_get_a_gained_line(tmp_path: Path) -> None:
    lo = {"status": "labels_only", "message": "Cancer-type path not available."}
    a, b = _tumours(tmp_path, A_READ.model_copy(update=lo), B_READ.model_copy(update=lo))
    cf = build_comparison(TumourSet((a, b), "A", True), PARAMS)
    assert _gained(cf.evolution) == [
        "Well-supported timed events in B and not in A: 9p LOH, MYC amplification"
    ]


def test_three_tumours_name_each_branch(tmp_path: Path) -> None:
    ts = load_tumour_set([(x, analysed(tmp_path, x)) for x in ("A", "B", "C")], "A", True)
    reads = {"A": A_READ, "B": B_READ, "C": _reading(_event("1q_gain", "gain", "after"))}
    tumours = tuple(
        replace(t, results=t.results.model_copy(update={"evolution": reads[t.label]}))
        for t in ts.tumours
    )
    cf = build_comparison(TumourSet(tumours, "A", True), PARAMS)
    assert _gained(cf.evolution) == [
        "Well-supported timed events in B and not in A: 9p LOH, MYC amplification",
        "Well-supported timed events in C and not in A: 1q gain",
    ]


def test_per_tumour_lines_carry_the_quality_note(tmp_path: Path) -> None:
    from onca.evolution.display import QC_NOTE

    a, b = _tumours(tmp_path, A_READ, B_READ.model_copy(update={"qc_unreliable": True}))
    cf = build_comparison(TumourSet((a, b), "A", True), PARAMS)
    assert f"B: Note: {QC_NOTE}" in cf.evolution
    assert f"A: Note: {QC_NOTE}" not in cf.evolution


def _departing(
    reading: EvolutionReading, cancer_type: str, *timing: tuple[str, str, str]
) -> EvolutionReading:
    """The reading with departures; each timing is (event_id, label, type_tier)."""
    from onca.evolution.departures import Departures, TimingDeparture

    dep = Departures(
        cancer_type=cancer_type,
        n_doubled=100,
        paths_version="t",
        timing_unlike=[
            TimingDeparture(
                event_id=i,
                kind="loss" if i.endswith("loss") else "gain",
                label=lab,  # type: ignore[arg-type]
                type_tier=tier,  # type: ignore[arg-type]
                fraction=0.8,
                ci_low=0.7,
                ci_high=0.9,
                n_timed=40,
            )
            for i, lab, tier in timing
        ],
        uncommon=[],
        matches=[],
        path_events=[],
        type_gain_timing=[],
    )
    return reading.model_copy(update={"cancer_type": cancer_type, "departures": dep})


def _three(tmp_path: Path, reads: dict[str, EvolutionReading | None]) -> list[str]:
    ts = load_tumour_set([(x, analysed(tmp_path, x)) for x in reads], "A", True)
    tumours = tuple(
        replace(t, results=t.results.model_copy(update={"evolution": reads[t.label]}))
        for t in ts.tumours
    )
    return build_comparison(TumourSet(tumours, "A", True), PARAMS).evolution


_GAIN8 = ("8q_gain", "before", "after")


def test_shared_timed_events_and_departures(tmp_path: Path) -> None:
    ra = _departing(
        _reading(_event("8q_gain", "gain", "before"), _event("20q_gain", "gain", "after")),
        "STAD",
        _GAIN8,
    )
    rb = _departing(
        _reading(_event("8q_gain", "gain", "before"), _event("17p_loss", "loss", "before")),
        "STAD",
        _GAIN8,
    )
    lines = _three(tmp_path, {"A": ra, "B": rb})
    assert (
        "A: Differs from TCGA STAD: 1 timing departure, 0 uncommon events "
        "(events with well-supported timing only)" in lines
    )
    assert "Shared timed events: 8q gain before doubling (A, B)" in lines
    assert (
        "Shared departures (each relative to its tumour's own cancer type): "
        "8q gain (A: STAD, B: STAD)"
    ) in lines
    # the two shared lines come directly before the research line
    assert lines[-3:] == [
        "Shared timed events: 8q gain before doubling (A, B)",
        "Shared departures (each relative to its tumour's own cancer type): "
        "8q gain (A: STAD, B: STAD)",
        RESEARCH_LINE,
    ]


def test_shared_departures_carry_badges(tmp_path: Path) -> None:
    """Gain timing is not validated, so a departure both tumours share says so."""
    ra = _departing(_reading(_event("8q_gain", "gain", "before", False)), "STAD", _GAIN8)
    rb = _departing(_reading(_event("8q_gain", "gain", "before", False)), "STAD", _GAIN8)
    head = "Shared departures (each relative to its tumour's own cancer type): "
    lines = _three(tmp_path, {"A": ra, "B": rb})
    assert f"{head}8q gain (A: STAD, B: STAD) (not validated)" in lines
    rb = _departing(_reading(_event("8q_gain", "gain", "before")), "STAD", _GAIN8)
    lines = _three(tmp_path, {"A": ra, "B": rb})
    assert f"{head}8q gain (A: STAD, B: STAD) (A: not validated; B: validated)" in lines


def test_shared_timed_events_carry_badges(tmp_path: Path) -> None:
    from onca.evolution.labels import UNTESTED_STATE

    untested = PathEvent(
        event_id="8q_gain", kind="gain", label="before", reason=UNTESTED_STATE,
        validated=True, counts=True,
    )  # fmt: skip
    ra = _departing(
        _reading(_event("8q_gain", "gain", "before"), _event("17p_loss", "loss", "before", False),
                 _event("9p_loh", "loh", "after", False)),
        "STAD",
    )  # fmt: skip
    rb = _departing(
        _reading(untested, _event("17p_loss", "loss", "before", False),
                 _event("9p_loh", "loh", "after", False)),
        "STAD",
    )  # fmt: skip
    lines = _three(tmp_path, {"A": ra, "B": rb})
    assert (
        "Shared timed events: 8q gain before doubling (A, B) "
        "(A: validated; B: untested allele state); "
        "17p loss before doubling (A, B) (not validated); "
        "9p LOH after doubling (A, B) (not validated)"
    ) in lines


def test_shared_lists_skip_unplaced_and_name_types(tmp_path: Path) -> None:
    ra = _departing(_reading(_event("8q_gain", "gain", "before")), "STAD", _GAIN8)
    undoubled = _reading(_event("8q_gain", "gain", "before")).model_copy(
        update={"status": "no_doubling", "message": "Evolution path not available: no doubling."}
    )
    rc = _departing(_reading(_event("8q_gain", "gain", "before")), "LUAD", _GAIN8)
    lines = _three(tmp_path, {"A": ra, "B": undoubled, "C": rc})
    assert "Shared timed events: 8q gain before doubling (A, C)" in lines
    assert (
        "Shared departures (each relative to its tumour's own cancer type): "
        "8q gain (A: STAD, C: LUAD)"
    ) in lines
    # Only one placed tumour: no shared lines at all.
    lines = _three(tmp_path, {"A": ra, "B": undoubled})
    assert not any(x.startswith("Shared") for x in lines)


def test_shared_none_and_ambiguous_never_counts(tmp_path: Path) -> None:
    ra = _departing(_reading(_event("8q_gain", "gain", "ambiguous")), "STAD")
    rb = _departing(_reading(_event("8q_gain", "gain", "ambiguous")), "STAD")
    lines = _three(tmp_path, {"A": ra, "B": rb})
    assert "Shared timed events: none" in lines and "Shared departures: none" in lines
    ra = _departing(_reading(_event("8q_gain", "gain", "before")), "STAD")
    rb = _departing(_reading(_event("8q_gain", "gain", "after")), "STAD")
    assert "Shared timed events: none" in _three(tmp_path, {"A": ra, "B": rb})


def test_comparison_with_old_result(tmp_path: Path) -> None:
    ra = _departing(_reading(_event("8q_gain", "gain", "before")), "STAD", _GAIN8)
    lines = _three(tmp_path, {"A": ra, "B": _reading(_event("8q_gain", "gain", "before"))})
    assert f"B: {DIFFERS_UNAVAILABLE}" in lines
    assert "Shared departures: none" in lines
    assert "Shared timed events: 8q gain before doubling (A, B)" in lines
