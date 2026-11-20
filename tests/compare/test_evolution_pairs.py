"""Comparisons show each tumour's evolution-path position and what the later one gained."""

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
from onca.evolution.display import NOT_RUN_TEXT, RESEARCH_LINE, evolution_line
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
    assert "(1 before-doubling, 0 after-doubling events)" in evolution_line(A_READ)
    a, b = _tumours(tmp_path, A_READ, B_READ)
    cf = build_comparison(TumourSet((a, b), "A", True), PARAMS)
    assert cf.evolution == [
        "A: " + evolution_line(A_READ),
        "B: " + evolution_line(B_READ),
        "Gained since A: 9p LOH, MYC amplification",
        RESEARCH_LINE,
    ]
    assert "Gained since A: 9p LOH, MYC amplification" in summary_text(cf)


def test_gained_none_when_nothing_new(tmp_path: Path) -> None:
    a, b = _tumours(tmp_path, B_READ, A_READ)
    cf = build_comparison(TumourSet((a, b), "A", True), PARAMS)
    assert "Gained since A: none" in cf.evolution


def test_pre_stage_tumour_says_not_run_and_has_no_gained(tmp_path: Path) -> None:
    a, b = _tumours(tmp_path, A_READ, None)
    cf = build_comparison(TumourSet((a, b), "A", True), PARAMS)
    assert f"B: Evolution path: {NOT_RUN_TEXT}" in cf.evolution
    assert not any(x.startswith("Gained since") for x in cf.evolution)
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
    assert len(cf.evolution) == 3 and not any(x.startswith("Gained") for x in cf.evolution)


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
