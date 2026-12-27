"""Figures 7 (arm bars against the tumour's baseline) and 8 (percentile strips)."""

from __future__ import annotations

import json
import re
from pathlib import Path

import vl_convert as vlc

from onca.figures import charts as C
from onca.figures import data as D
from onca.figures import render
from onca.figures.options import resolve_options
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.models import TumourProfile
from onca.type_panel_compute import ArmBar, TypePanel
from onca.type_panel_display import PANEL_QC_NOTE, panel_source
from tests.figures.helpers import written
from tests.helpers import busy_profile, make_profile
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
    assert C.STRIPS_KEY.split("{dark}")[0] + C.STRIP_SHADES[0] in fig8 and C.STRIP_LIMITS in fig8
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


def _low_coverage_genome() -> TumourProfile:
    """1+1 everywhere, chr7 at 3+0, 3 Mb of chr20 at 2+1 and no segment at all on chr5."""
    specs = []
    for c in AUTOSOMES:
        n = chromosome_length(GenomeBuild.GRCH38, c)
        if c == "7":
            specs.append((c, 1, n, 3.0, 3.0, 0.0))
        elif c == "20":
            specs.append((c, 1, 3_000_000, 3.0, 2.0, 1.0))
        elif c != "5":
            specs.append((c, 1, n, 2.0, 1.0, 1.0))
    return make_profile(specs, build=GenomeBuild.GRCH38)


def test_arms_covered_too_little_are_marked_not_drawn_as_unchanged(tmp_path: Path) -> None:
    path = written(tmp_path, _low_coverage_genome(), cancer_type="BRCA")
    t = D.figure_tables(D.load_figure_input(path), OPTS)
    svg = vlc.vegalite_to_svg(C.arm_bars_chart(t, OPTS).to_dict())
    assert svg.count(">n/a</text>") == 4  # 5p, 5q, 20p, 20q
    assert C.ARM_BARS_NOT_CALLED_NOTE in _text(C.arm_bars_chart(t, OPTS))
    notes = render._notes(t, OPTS)
    assert "Arm 20p: not called (coverage below the minimum)" in notes
    assert "Arm 7p: +1.00 copies vs baseline; TCGA" in notes  # 3+0: LOH, but not copy-neutral
    whole = _text(C.arm_bars_chart(_tables(_tp(arms=[_bar("1p", 1.0)])), OPTS))
    assert C.ARM_BARS_NOT_CALLED_NOTE not in whole


def test_bars_saved_by_an_older_version_are_corrected_when_drawn(tmp_path: Path) -> None:
    path = written(tmp_path, _low_coverage_genome(), cancer_type="BRCA")
    inp = D.load_figure_input(path)
    panel = inp.results.type_panel
    assert panel is not None
    old = {
        "7p": {"delta": 1.0, "state": "gain", "loh": True},
        "20p": {"delta": 1.0, "state": "gain", "loh": False},
    }
    arms = [a.model_copy(update=old.get(a.arm, {})) for a in panel.arms]
    results = inp.results.model_copy(update={"type_panel": panel.model_copy(update={"arms": arms})})
    t = D.figure_tables(D.FigureInput(results, inp.bundle), OPTS)
    assert isinstance(t.panel, TypePanel)
    rows = {r["arm"]: r for r in C.arm_bar_rows(t.panel, OPTS["fig.chromosomes"])}
    assert rows["7p"]["loh"] is False and "LOH" not in rows["7p"]["tooltip"]
    assert rows["20p"]["called"] is False and "not called" in rows["20p"]["tooltip"]


def _fills(svg: str, label: str) -> set[str]:
    """Fill colours of the solid marks whose hover text (aria-label) contains `label`; the
    faint shading behind figure 7's bars (opacity 0.2) is left out."""
    marks = [p for p in re.findall(r"<path [^>]*>", svg) if label in p and "opacity" not in p]
    return {m for p in marks for m in re.findall(r'fill="(#[0-9a-f]{6})"', p)}


def test_gain_is_vermilion_and_loss_is_sky_blue_in_every_figure(tmp_path: Path) -> None:
    """The colours are written out here, so swapping them anywhere in the code fails."""
    gain, loss = "#d55e00", "#56b4e9"
    b = GenomeBuild.GRCH38
    specs = []
    for c in AUTOSOMES:
        total = {"7": 3.0, "3": 1.0}.get(c, 2.0)
        specs.append((c, 1, chromosome_length(b, c), total, total - 1.0, 1.0))
    path = written(tmp_path, make_profile(specs, build=b), cancer_type="BRCA")
    t = D.figure_tables(D.load_figure_input(path), OPTS)
    svgs = {k: vlc.vegalite_to_svg(c.to_dict()) for k, c in render.build_charts(t, OPTS).items()}

    seg = re.findall(r"<line [^>]*>", svgs["fig1"])
    for where, colour in (("chr7:", gain), ("chr3:", loss)):
        (line,) = [x for x in seg if f"segment: {where}" in x and "state: " in x]
        assert f'stroke="{colour}"' in line
    assert _fills(svgs["fig2"], "Arm 7p: gain") == {gain}
    assert _fills(svgs["fig2"], "Arm 3p: loss") == {loss}
    assert _fills(svgs["fig7"], "Arm 7p: +1.00") == {gain}
    assert _fills(svgs["fig7"], "Arm 3p: \N{MINUS SIGN}1.00") == {loss}


def test_strips_have_no_gridlines_to_mistake_for_tumours(tmp_path: Path) -> None:
    path = written(tmp_path, busy_profile(), cancer_type="BRCA")
    t = D.figure_tables(D.load_figure_input(path), OPTS)
    svg = vlc.vegalite_to_svg(C.panel_strips_chart(t, OPTS).to_dict())
    assert "role-axis-grid" not in svg
    assert "#999999" in svg  # the tumours' own ticks are still drawn
