"""Figures 7 (arm bars against the tumour's baseline) and 8 (percentile strips)."""

from __future__ import annotations

import json
from pathlib import Path

import vl_convert as vlc

from onca.figures import charts as C
from onca.figures import data as D
from onca.figures import render
from onca.figures.options import resolve_options
from onca.type_panel_compute import ArmBar, TypePanel
from onca.type_panel_display import PANEL_QC_NOTE, panel_source
from tests.figures.helpers import written
from tests.helpers import busy_profile
from tests.test_type_panel_display import _row, _tp

OPTS = resolve_options({}, {})


def _tables(panel: TypePanel | D.Gap, **kw: object) -> D.FigureTables:
    t = D.FigureTables.__new__(D.FigureTables)  # only figures 7 and 8 are drawn
    values = {
        "panel": panel,
        "panel_values": {},
        "qc_failed": False,
        "chromosomes": OPTS["fig.chromosomes"],
        "header": {"sample": "s", "build": "hg38", "onca_version": "0", "custom": ""},
    }
    for k, v in (values | kw).items():
        object.__setattr__(t, k, v)
    return t


def _bar(arm: str, delta: float | None, state: str = "gain", **kw: object) -> ArmBar:
    base = {
        "arm": arm,
        "chromosome": arm[:-1],
        "delta": delta,
        "state": state,
        "loh": False,
        "type_gain": 0.3,
        "type_loss": 0.1,
        "type_n": 12,
    }
    return ArmBar(**(base | kw))


def _text(chart: C.Chart) -> str:
    return json.dumps(chart.to_dict())


def test_fig7_and_fig8_registered(tmp_path: Path) -> None:
    path = written(tmp_path, busy_profile(), cancer_type="BRCA")
    t = D.figure_tables(D.load_figure_input(path), OPTS)
    assert isinstance(t.panel, TypePanel) and t.panel_values
    charts = render.build_charts(t, OPTS)
    assert {"fig7", "fig8"} <= set(charts)
    fig7, fig8 = _text(charts["fig7"]), _text(charts["fig8"])
    assert C.arm_bars_title(t.panel.baseline) in fig7
    assert C.arm_bars_note(t.panel.baseline) in fig7
    assert panel_source(t.panel) in fig7 and panel_source(t.panel) in fig8
    assert C.STRIPS_KEY in fig8
    for name in ("fig7", "fig8"):
        assert vlc.vegalite_to_svg(charts[name].to_dict())  # both render
    notes = render._notes(t, OPTS)
    assert "Figure 7" in notes and "Figure 8" in notes


def test_arm_bars_gap_without_wgd() -> None:
    panel = _tp(doubled=None, baseline=None, arms=[_bar("1p", None, "not_called")])
    text = _text(C.arm_bars_chart(_tables(panel), OPTS))
    assert C.NO_BASELINE in text


def test_arm_bars_clip_keeps_tooltip_value() -> None:
    panel = _tp(arms=[_bar("8q", 6.0), _bar("9p", -2.0, "loss", loh=False)])
    rows = C.arm_bar_rows(panel, OPTS["fig.chromosomes"])
    eight = next(r for r in rows if r["arm"] == "8q")
    assert eight["shown"] == C.ARM_BARS_CLIP and eight["capped"]
    assert "+6" in eight["tooltip"] and "clipped" in eight["tooltip"]
    nine = next(r for r in rows if r["arm"] == "9p")
    assert nine["shown"] == -2.0 and not nine["capped"]
    assert vlc.vegalite_to_svg(C.arm_bars_chart(_tables(panel), OPTS).to_dict())


def test_arm_bars_type_shading_and_loh() -> None:
    panel = _tp(arms=[_bar("3p", 0.0, "neutral", loh=True)])
    (row,) = C.arm_bar_rows(panel, OPTS["fig.chromosomes"])
    assert row["type_up"] == C.TYPE_SHADE_SCALE * 0.3
    assert row["type_down"] == -C.TYPE_SHADE_SCALE * 0.1
    assert "copy-neutral LOH" in row["tooltip"] and "n = 12" in row["tooltip"]


def test_figures_gap_for_old_result() -> None:
    gap = D.Gap("old")
    assert "old" in _text(C.arm_bars_chart(_tables(gap), OPTS))
    assert "old" in _text(C.panel_strips_chart(_tables(gap), OPTS))


def test_strips_without_packaged_values_say_so() -> None:
    panel = _tp(rows=[_row(), _row(measure="aneuploidy.score", value=3.0, validated=False)])
    text = _text(C.panel_strips_chart(_tables(panel), OPTS))
    assert C.strips_missing_note(panel.panel_version) in text
    assert "(not validated)" in text


def test_figures_carry_qc_note_when_failed() -> None:
    panel = _tp(arms=[_bar("1p", 1.0)])
    for chart in (C.arm_bars_chart, C.panel_strips_chart):
        assert PANEL_QC_NOTE in _text(chart(_tables(panel, qc_failed=True), OPTS))
        assert PANEL_QC_NOTE not in _text(chart(_tables(panel), OPTS))
