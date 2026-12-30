"""Figure 6 (one tumour) and comparison figure 5: the evolution map of timed arm events against
the cancer type's own timing, read from the saved departures (never the packaged paths)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
import vl_convert as vlc

from onca.evolution.departures import TypeGainTiming
from onca.evolution.display import DIFFERS_UNAVAILABLE, DRAFT_NOTE, QC_NOTE
from onca.evolution.labels import UNTESTED_STATE
from onca.evolution.reading import EvolutionReading
from onca.figures import charts as C
from onca.figures import compare_charts as CC
from onca.figures import data as D
from onca.figures import render
from onca.figures.compare_data import ComparisonTables
from onca.figures.options import resolve_options
from onca.genome import GenomeBuild
from tests.evolution.helpers import patch_luad_path
from tests.evolution.test_display import _ev, placed
from tests.evolution.test_display_departures import _dep
from tests.evolution.test_reading import doubled_with_17p_loss
from tests.evolution_helpers import labelled
from tests.figures.helpers import written

OPTS = resolve_options({}, {})
CAPTION_START = "Arms only: doubling copies the whole genome and has no location."


def _stad(**kw: object) -> EvolutionReading:
    """A placed STAD reading: 8q gain before doubling (a departure: STAD has it after), 17p loss
    after (a departure), 7p gain after (matches), 9p copy-neutral LOH, 3p loss with its LOH,
    2q gain in an untested allele state, 1q gain ambiguous, MYC amplified."""
    dep = _dep(
        type_gain_timing=[
            TypeGainTiming(event_id="8q_gain", share_before=9 / 219, share_after=41 / 219),
            TypeGainTiming(event_id="7p_gain", share_before=0.05, share_after=0.3),
        ]
    )
    base: dict[str, object] = {
        "cancer_type": "STAD",
        "events": [
            _ev("8q_gain", "gain", "before", True),
            _ev("17p_loss", "loss", "after", False),
            _ev("7p_gain", "gain", "after", True),
            _ev("9p_loh", "loh", "after", True),
            _ev("3p_loss", "loss", "before", False),
            _ev("3p_loh", "loh", "before", False),
            _ev("2q_gain", "gain", "after", True, UNTESTED_STATE),
            _ev("1q_gain", "gain", "ambiguous", True, "gain size fits either side"),
            _ev("MYC_amp", "amplification", "present", True),
        ],
        "departures": dep,
    }
    return placed(**{**base, **kw})


def _tables(ev: EvolutionReading | D.Gap, sample: str = "s") -> D.FigureTables:
    t = D.FigureTables.__new__(D.FigureTables)  # only the evolution map is drawn
    object.__setattr__(t, "evolution", ev)
    object.__setattr__(t, "chromosomes", OPTS["fig.chromosomes"])
    object.__setattr__(
        t, "header", {"sample": sample, "build": "hg38", "onca_version": "0", "custom": ""}
    )
    return t


def _row(rows: list[dict[str, object]], arm: str) -> dict[str, object]:
    return next(r for r in rows if r["arm"] == arm)


def test_map_rows_type_shares() -> None:
    rows = C.evolution_map_rows(_stad())
    r8q = _row(rows, "8q")
    assert r8q["type_after"] == pytest.approx(41 / 219, abs=1e-9)
    assert r8q["type_before"] == pytest.approx(9 / 219, abs=1e-9)
    assert r8q["type_known"] is True
    absent = _row(rows, "3p")  # no gain of 3p in the type's path: not available, not 0%
    assert absent["type_known"] is False
    assert absent["type_before"] == 0.0 and absent["type_after"] == 0.0  # placeholders only
    loss_arm = _row(rows, "17p")  # the type row shows gains only
    assert loss_arm["type_before"] == 0.0 and loss_arm["type_after"] == 0.0


def test_map_rows_one_per_arm_in_genome_order() -> None:
    rows = C.evolution_map_rows(_stad())
    arms = [r["arm"] for r in rows]
    assert arms[:4] == ["1p", "1q", "2p", "2q"] and arms[-2:] == ["21q", "22q"]
    assert len(arms) == len(set(arms)) == 39
    assert _row(rows, "13q")["chromosome"] == "13"


def test_map_marks_departures_and_loh() -> None:
    rows = C.evolution_map_rows(_stad())
    r8q, r17p, r7p = _row(rows, "8q"), _row(rows, "17p"), _row(rows, "7p")
    assert (r8q["event"], r8q["label"], r8q["departure"]) == ("gain", "before", True)
    assert (r17p["event"], r17p["label"], r17p["departure"]) == ("loss", "after", True)
    assert (r7p["event"], r7p["label"], r7p["departure"]) == ("gain", "after", False)
    r1q = _row(rows, "1q")
    assert (r1q["event"], r1q["label"], r1q["departure"]) == ("gain", "ambiguous", False)
    r9p = _row(rows, "9p")
    assert r9p["loh"] is True and r9p["event"] == "" and r9p["label"] == ""
    r3p = _row(rows, "3p")  # LOH beside a loss is the loss's own allele loss: no marker
    assert r3p["event"] == "loss" and r3p["loh"] is False
    assert [r["arm"] for r in rows if r["loh"]] == ["9p"]
    blank = _row(rows, "5q")
    assert (blank["event"], blank["label"], blank["departure"]) == ("", "", False)


def test_map_has_no_loh_timing() -> None:
    rows = C.evolution_map_rows(_stad())
    for r in rows:
        assert [k for k in r if "loh" in k.lower()] == ["loh"]  # a flag, never a share
        assert isinstance(r["loh"], bool)
    spec = json.dumps(C.evolution_map_chart(_tables(_stad()), OPTS).to_dict())
    assert "LOH timing is not shown" in spec


def test_map_chart_caption_and_render() -> None:
    spec = C.evolution_map_chart(_tables(_stad()), OPTS).to_dict()
    text = json.dumps(spec)
    caption = (
        f"{CAPTION_START} Type row: share of doubled TCGA STAD tumours with the arm's gain timed "
        "before or after doubling (n = 219); LOH timing is not shown."
    )
    assert caption in text
    assert "MYC" not in text  # amplifications are not arm events
    svg = vlc.vegalite_to_svg(spec)
    assert svg.lstrip().startswith("<svg") and len(svg) > 1000


def test_map_gap_for_gap_unplaced_and_old_reading() -> None:
    gap = json.dumps(
        C.evolution_map_chart(_tables(D.Gap("evolution path not run")), OPTS).to_dict()
    )
    assert "evolution path not run" in gap and CAPTION_START not in gap
    msg = "Cancer-type path not available: no cancer type given."
    unplaced = _stad(status="labels_only", message=msg, departures=None)
    assert msg in json.dumps(C.evolution_map_chart(_tables(unplaced), OPTS).to_dict())
    old = json.dumps(C.evolution_map_chart(_tables(_stad(departures=None)), OPTS).to_dict())
    assert DIFFERS_UNAVAILABLE in old and CAPTION_START not in old


def test_build_charts_includes_fig6_for_placed_and_gap_otherwise(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    patch_luad_path(monkeypatch)
    path = written(tmp_path / "a", doubled_with_17p_loss(), "LUAD")
    t = D.figure_tables(D.load_figure_input(path), OPTS)
    assert not isinstance(t.evolution, D.Gap) and t.evolution.departures is not None
    charts = render.build_charts(t, OPTS)
    assert "fig6" in charts
    placed_text = json.dumps(charts["fig6"].to_dict())
    assert "doubled TCGA LUAD tumours" in placed_text and "(n = 50)" in placed_text
    rep = render.write_figures(t, OPTS, path, ())
    assert "fig6.vl.json" in rep.written
    notes = (rep.folder / "notes.txt").read_text(encoding="utf-8")
    assert "Figure 6 - evolution map" in notes

    other = written(tmp_path / "b")
    t2 = D.figure_tables(D.load_figure_input(other), OPTS)
    gap_text = json.dumps(render.build_charts(t2, OPTS)["fig6"].to_dict())
    assert CAPTION_START not in gap_text


def _comparison(per: dict[str, D.FigureTables]) -> ComparisonTables:
    return ComparisonTables(
        build=GenomeBuild.GRCH38,
        chromosomes=OPTS["fig.chromosomes"],  # type: ignore[arg-type]
        labels=tuple(per),
        baseline=None,
        relationship="related",
        onca_version="0",
        caveats=[],
        quality=[],
        per_tumour=per,
        arms=[],
        regions=[],
        genes=[],
        difference={},
        regions_unassessed={},
    )


def test_comparison_fig5_stacks_placed_tumours_only() -> None:
    msg = "Evolution path not available: no doubling detected."
    unplaced = _stad(status="no_doubling", message=msg, departures=None)
    t = _comparison(
        {
            "A": _tables(_stad(), "A"),
            "B": _tables(unplaced, "B"),
            "C": _tables(_stad(cancer_type="STAD"), "C"),
        }
    )
    spec = CC.evolution_map_comparison_chart(t, OPTS).to_dict()
    titles = [row["title"]["text"] for row in spec["vconcat"]]
    assert titles == ["A - TCGA STAD", "C - TCGA STAD"]
    assert f"B: {msg}" in json.dumps(spec)  # left out, with its reason
    svg = vlc.vegalite_to_svg(spec)
    assert svg.lstrip().startswith("<svg")


def test_comparison_fig5_gap_when_none_placed() -> None:
    msg = "Evolution path not available: no doubling detected."
    unplaced = _stad(status="no_doubling", message=msg, departures=None)
    t = _comparison({"A": _tables(unplaced, "A"), "B": _tables(D.Gap("not run"), "B")})
    text = json.dumps(CC.evolution_map_comparison_chart(t, OPTS).to_dict())
    assert CC.NO_PLACED_TUMOUR in text and f"A: {msg}" in text and "B: not run" in text


def _tooltips(spec: dict[str, object]) -> dict[str, str]:
    return {
        row["arm"]: row["tooltip"]
        for ds in spec["datasets"].values()  # type: ignore[attr-defined]
        for row in ds
        if "timing" in row
    }


def test_map_marks_timing_not_validated() -> None:
    rows = C.evolution_map_rows(_stad())
    assert _row(rows, "8q")["validated"] is True
    assert _row(rows, "17p")["validated"] is False  # loss timing is not validated
    assert _row(rows, "2q")["validated"] is False  # gain in an untested allele state
    tips = _tooltips(C.evolution_map_chart(_tables(_stad()), OPTS).to_dict())
    assert C.OLD_WEAK_TIMING in tips["17p"] and C.OLD_WEAK_TIMING in tips["2q"]
    assert C.OLD_WEAK_TIMING not in tips["8q"] and C.OLD_WEAK_TIMING not in tips["7p"]
    assert "copy-neutral LOH" in tips["9p"] and "LOH" not in tips["3p"]
    notes = {line.split(" ")[0]: line for line in C.map_note_lines(_stad())}
    assert C.OLD_WEAK_TIMING in notes["17p"] and C.OLD_WEAK_TIMING in notes["2q"]
    assert C.OLD_WEAK_TIMING not in notes["8q"] and C.OLD_WEAK_TIMING not in notes["7p"]
    assert "Copy-neutral LOH on: 9p" in C.map_note_lines(_stad())


def test_the_type_rows_label_fits_beside_the_row() -> None:
    """A label longer than the row left a wide gap between the tumour and its type."""
    svg = vlc.vegalite_to_svg(C.evolution_map_chart(_tables(_stad()), OPTS).to_dict())
    lines = [x for x in ("no passed", "independent check", "covers it") if f">{x}<" in svg]
    assert lines == ["no passed", "independent check", "covers it"]


def test_map_words_for_weak_timing_follow_the_age_of_the_reading() -> None:
    new = _stad(events=[labelled(e) for e in _stad().events])
    for r, said, unsaid in (
        (_stad(), C.OLD_WEAK_TIMING, C.WEAK_TIMING),
        (new, C.WEAK_TIMING, C.OLD_WEAK_TIMING),
    ):
        tip = _tooltips(C.evolution_map_chart(_tables(r), OPTS).to_dict())["17p"]
        note = next(x for x in C.map_note_lines(r) if x.startswith("17p"))
        for text in (tip, note):
            assert said in text and unsaid not in text


def test_gained_arm_with_loh_has_no_copy_neutral_marker() -> None:
    # labels.arm_events gives a gain and an LOH for a gained LOH arm (e.g. 3:0): not copy-neutral
    r = _stad(
        events=[
            _ev("5p_gain", "gain", "after", True),
            _ev("5p_loh", "loh", "before", True),
            _ev("9p_loh", "loh", "after", True),
        ]
    )
    rows = C.evolution_map_rows(r)
    assert _row(rows, "5p")["loh"] is False and _row(rows, "5p")["event"] == "gain"
    assert [x["arm"] for x in rows if x["loh"]] == ["9p"]
    assert "LOH" not in _tooltips(C.evolution_map_chart(_tables(r), OPTS).to_dict())["5p"]
    assert "Copy-neutral LOH on: 9p" in C.map_note_lines(r)


def _type_rows(spec: dict[str, object]) -> list[dict[str, object]]:
    return [
        row
        for ds in spec["datasets"].values()  # type: ignore[attr-defined]
        for row in ds
        if "percent" in row
    ]


def test_type_row_gain_absent_from_path_is_not_available() -> None:
    spec = C.evolution_map_chart(_tables(_stad()), OPTS).to_dict()
    rows = _type_rows(spec)
    known = [r for r in rows if "side" in r]
    assert {r["arm"] for r in known} == {"8q", "7p"}  # the gains in type_gain_timing only
    unknown = _na_rows(spec)
    absent = next(r for r in unknown if r["arm"] == "3p")
    assert absent["tooltip"] == "3p gain: no before/after majority stored for doubled TCGA STAD"
    assert not any(r["arm"] == "3p" for r in rows)  # no bar of any height, so never read as %
    text = json.dumps(spec)
    assert "n/a: not available, no before/after majority stored for doubled TCGA STAD." in text
    assert "Grey:" not in text
    assert '"color": "#dddddd"' not in text  # the old full-height grey bar is gone
    assert '"color": "#767676"' in text  # readable grey text mark (4.5:1 on white)
    assert vlc.vegalite_to_svg(spec).lstrip().startswith("<svg")


def _na_rows(spec: dict[str, object]) -> list[dict[str, object]]:
    return [
        row
        for ds in spec["datasets"].values()  # type: ignore[attr-defined]
        for row in ds
        if row.get("text") == "n/a"
    ]


def test_type_row_na_mark_only_for_absent_gains() -> None:
    spec = C.evolution_map_chart(_tables(_stad()), OPTS).to_dict()
    na_arms = {r["arm"] for r in _na_rows(spec)}
    assert "3p" in na_arms and not na_arms & {"8q", "7p"}
    assert vlc.vegalite_to_svg(spec).lstrip().startswith("<svg")


def test_symbols_white_on_the_dark_after_tile() -> None:
    text = json.dumps(C.evolution_map_chart(_tables(_stad()), OPTS).to_dict())
    assert "datum.timing == 'after' && datum.validated" in text
    assert '"value": "white"' in text and '"value": "black"' in text


def test_map_subtitle_carries_qc_and_draft_notes() -> None:
    qc = json.dumps(C.evolution_map_chart(_tables(_stad(qc_unreliable=True)), OPTS).to_dict())
    assert QC_NOTE in qc and DRAFT_NOTE in qc  # placed() readings are drafts
    clean = _stad(qc_unreliable=False, draft=False)
    text = json.dumps(C.evolution_map_chart(_tables(clean), OPTS).to_dict())
    assert QC_NOTE not in text and DRAFT_NOTE not in text
    old = json.dumps(
        C.evolution_map_chart(_tables(_stad(departures=None, qc_unreliable=True)), OPTS).to_dict()
    )
    assert DIFFERS_UNAVAILABLE in old and QC_NOTE in old


def test_comparison_fig5_placed_without_departures_is_a_gap_panel() -> None:
    t = _comparison(
        {
            "A": _tables(_stad(draft=False), "A"),
            "B": _tables(_stad(departures=None, qc_unreliable=True, draft=False), "B"),
        }
    )
    spec = CC.evolution_map_comparison_chart(t, OPTS).to_dict()
    panels = spec["vconcat"]
    assert [p["title"]["text"] for p in panels] == ["A - TCGA STAD", "B - TCGA STAD"]
    assert DIFFERS_UNAVAILABLE in json.dumps(spec)  # the gap panel's text (datasets hoisted)
    assert not any(CAPTION_START in x for x in panels[1]["title"]["subtitle"])
    assert any(CAPTION_START in x for x in panels[0]["title"]["subtitle"])
    assert QC_NOTE in panels[1]["title"]["subtitle"]  # per-panel note
    assert QC_NOTE not in panels[0]["title"]["subtitle"]
    assert vlc.vegalite_to_svg(spec).lstrip().startswith("<svg")


def test_map_says_the_types_gain_timing_is_not_validated(monkeypatch: pytest.MonkeyPatch) -> None:
    d = _stad().departures
    assert d is not None
    for validated in (False, True):
        monkeypatch.setattr(C, "feature_validated", lambda key, v=validated: v)
        assert (
            "No passed independent check covers the type's gain timing" in C.map_caption(d)
        ) is not validated
