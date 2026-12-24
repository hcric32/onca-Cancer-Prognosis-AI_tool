"""Figure 5, the evolution path."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest
import vl_convert as vlc

from onca.evolution.display import DRAFT_NOTE, RESEARCH_LINE, evolution_line
from onca.figures import charts as C
from onca.figures import data as D
from onca.figures import render
from onca.figures.options import resolve_options
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.models import TumourProfile
from tests.evolution.helpers import patch_luad_path
from tests.evolution.test_reading import doubled_with_17p_loss
from tests.figures.helpers import written
from tests.helpers import make_profile

OPTS = resolve_options({}, {})


def test_fig5_written_for_placed_tumour(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    patch_luad_path(monkeypatch)
    results_path = written(tmp_path, doubled_with_17p_loss(), "LUAD")
    inp = D.load_figure_input(results_path)
    opts = resolve_options({}, {})
    t = D.figure_tables(inp, opts)
    assert not isinstance(t.evolution, D.Gap) and t.evolution.status == "placed"
    rep = render.write_figures(t, opts, results_path, ())
    assert "fig5.vl.json" in rep.written
    spec = (rep.folder / "fig5.vl.json").read_text(encoding="utf-8")
    assert "17p loss" in spec and "Doubled TCGA tumours with the event (%)" in spec
    assert "event next" not in spec
    assert "Versus doubling" in spec  # header row
    assert "TCGA LUAD, n = 50" in spec  # cohort and n in the title block
    notes = (rep.folder / "notes.txt").read_text(encoding="utf-8")
    block = notes.split("Figure 5 - evolution path")[1]
    assert evolution_line(t.evolution) in block
    assert block.count(RESEARCH_LINE) == 1


def test_fig5_gap_when_not_run(tmp_path: Path):
    results_path = written(tmp_path)
    inp = D.load_figure_input(results_path)
    inp = D.FigureInput(inp.results.model_copy(update={"evolution": None}), inp.bundle)
    opts = resolve_options({}, {})
    t = D.figure_tables(inp, opts)
    assert isinstance(t.evolution, D.Gap) and "evolution path not run" in t.evolution.message
    rep = render.write_figures(t, opts, results_path, ())
    assert "fig5.vl.json" in rep.written
    notes = (rep.folder / "notes.txt").read_text(encoding="utf-8")
    assert "evolution path not run" in notes


def test_fig5_shows_ambiguous_reason_and_cohort_without_n():
    from onca.evolution.display import cohort_text
    from tests.evolution.test_display import _ev, placed

    reason = "gain size fits either side"
    r = placed(events=[_ev("1q_gain", "gain", "ambiguous", True, reason)])
    t = D.FigureTables.__new__(D.FigureTables)  # only the evolution chart is drawn
    object.__setattr__(t, "evolution", r)
    object.__setattr__(
        t,
        "header",
        {"sample": "s", "build": "hg38", "onca_version": "0", "custom": ""},
    )
    spec = C.evolution_chart(t, resolve_options({}, {})).to_dict()
    assert reason in str(spec)
    labels = placed(
        status="labels_only", message="Cancer-type path not available: no cancer type given."
    )
    assert cohort_text(labels) == labels.message


def test_fig5_wraps_long_reason():
    from tests.evolution.test_display import _ev, placed

    reason = "the gain size is compatible with an event on either side of the doubling " * 2
    r = placed(events=[_ev("1q_gain", "gain", "ambiguous", True, reason.strip())])
    t = D.FigureTables.__new__(D.FigureTables)
    object.__setattr__(t, "evolution", r)
    object.__setattr__(
        t, "header", {"sample": "s", "build": "hg38", "onca_version": "0", "custom": ""}
    )
    spec = C.evolution_chart(t, resolve_options({}, {})).to_dict()
    notes = [
        row["note"]
        for ds in spec["datasets"].values()
        for row in ds
        if "note" in row and row["note"] and row["note"] != "Note"
    ]
    assert notes and "\n" in notes[0] and all(len(x) <= 45 for x in notes[0].split("\n"))


def _doubled(over: dict[str, tuple[float, float]]) -> TumourProfile:
    """A doubled genome, 2+2 on every autosome except those in `over`."""
    b = GenomeBuild.GRCH38
    specs = []
    for c in AUTOSOMES:
        ma, mi = over.get(c, (2.0, 2.0))
        specs.append((c, 1, chromosome_length(b, c), ma + mi, ma, mi))
    return make_profile(specs, build=b)


def _drawn(tmp_path: Path, over: dict[str, tuple[float, float]], **flags: bool) -> str:
    t = D.figure_tables(D.load_figure_input(written(tmp_path, _doubled(over), "LUAD")), OPTS)
    assert not isinstance(t.evolution, D.Gap) and t.evolution.status == "placed"
    ev = t.evolution.model_copy(update=flags)
    return vlc.vegalite_to_svg(C.evolution_chart(replace(t, evolution=ev), OPTS).to_dict())


def test_fig5_carries_the_quality_and_draft_notes(tmp_path: Path) -> None:
    over = {"3": (2.0, 1.0)}
    svg = _drawn(tmp_path / "a", over, qc_unreliable=True, draft=True)
    assert "Not reliable for evolution conclusions (input quality fails)." in svg
    assert DRAFT_NOTE in svg
    svg = _drawn(tmp_path / "b", over, qc_unreliable=False, draft=False)
    assert "Not reliable" not in svg and DRAFT_NOTE not in svg


def test_fig5_without_events_says_so_and_keeps_the_bars(tmp_path: Path) -> None:
    svg = _drawn(tmp_path, {})
    assert "No arm gain, loss or LOH was called, so there is no event to time" in svg
    assert "Doubled TCGA tumours with the event (%)" in svg


def test_fig5_bar_panel_says_these_are_events_the_tumour_lacks(tmp_path: Path) -> None:
    svg = _drawn(tmp_path, {"3": (2.0, 1.0)})
    assert "After-doubling events common in doubled TCGA LUAD tumours" in svg
    assert "that this tumour lacks" in svg
