import json
import shutil
from pathlib import Path

import pytest

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.figures.data import (
    Cutoffs,
    FigureError,
    FigureInput,
    _class,
    colour_rule,
    cutoffs,
    figure_tables,
    genome_axis,
    has_allele_data,
    header_facts,
    load_figure_input,
    reference_lines,
    regions_validation,
    segment_rows,
)
from onca.figures.options import resolve_options
from onca.genome import GenomeBuild, chromosome_length
from onca.params import resolve_user_params
from onca.results import write_results
from onca.tools.registry import default_tools
from tests.figures.helpers import figure_input, focal_profile, written
from tests.helpers import make_profile
from tests.test_cin_signatures import FakeBackend


def test_axis_lays_chromosomes_end_to_end_in_order() -> None:
    axis = genome_axis(GenomeBuild.GRCH38, ("1", "2", "X"))
    assert [a.chromosome for a in axis] == ["1", "2", "X"]
    assert axis[1].offset == chromosome_length(GenomeBuild.GRCH38, "1")
    assert axis[2].offset == axis[1].offset + axis[1].length
    assert [a.band for a in axis] == [0, 1, 0]


def test_axis_lengths_follow_the_build() -> None:
    a19 = genome_axis(GenomeBuild.GRCH37, ("1",))[0].length
    a38 = genome_axis(GenomeBuild.GRCH38, ("1",))[0].length
    assert a19 != a38


def test_missing_evidence_is_a_figure_error(tmp_path: Path) -> None:
    results = written(tmp_path)
    shutil.rmtree(results.parent / "evidence")
    with pytest.raises(FigureError) as e:
        load_figure_input(results)
    assert e.value.kind == "missing" and "onca evidence build" in str(e.value)


def test_outdated_evidence_is_a_figure_error(tmp_path: Path) -> None:
    results = written(tmp_path)
    mp = results.parent / "evidence" / "manifest.json"
    manifest = json.loads(mp.read_text(encoding="utf-8"))
    manifest["schema_version"] = "1"
    mp.write_text(json.dumps(manifest), encoding="utf-8")
    with pytest.raises(FigureError) as e:
        load_figure_input(results)
    assert e.value.kind == "outdated" and "older version of Onca" in str(e.value)


def test_unreadable_results_is_a_figure_error(tmp_path: Path) -> None:
    p = tmp_path / "results.json"
    p.write_text("{not json", encoding="utf-8")
    with pytest.raises(FigureError) as e:
        load_figure_input(p)
    assert e.value.kind == "results"


def test_segments_get_genome_positions_and_classes(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    opts = resolve_options({}, {})
    rows = segment_rows(inp, opts)
    amp = next(r for r in rows if r["chromosome"] == "11" and r["total_cn"] == 10.0)
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    axis = {a.chromosome: a for a in genome_axis(GenomeBuild.GRCH38, chroms)}
    assert (
        amp["x"] == axis["11"].offset + 69_000_000 and amp["x2"] == axis["11"].offset + 70_500_000
    )
    assert amp["cls"] == "amplification"
    deep = next(r for r in rows if r["chromosome"] == "9" and r["total_cn"] == 0.0)
    assert deep["cls"] == "deep_deletion" and deep["loh"] is False
    assert amp["where"] == "chr11:69,000,001-70,500,000"


def test_cap_keeps_the_true_value(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    rows = segment_rows(inp, resolve_options({}, {"fig.cn_cap": "6"}))
    amp = next(r for r in rows if r["total_cn"] == 10.0)
    assert amp["shown_cn"] == 6.0 and amp["capped"] is True and amp["cn_text"] == "10.00"
    assert amp["shown_major"] == 6.0


def test_chromosome_selection_filters_segments(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    rows = segment_rows(inp, resolve_options({}, {"fig.chromosomes": "11"}))
    assert {r["chromosome"] for r in rows} == {"11"}
    assert rows[0]["x"] == 0  # chr11 is now first on the axis


def test_reference_lines_use_the_values_actually_used(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    lines = {r["name"]: r for r in reference_lines(inp)}
    cut = cutoffs(inp)
    assert lines["baseline"]["value"] == cut.baseline == 2
    assert lines["amplification"]["value"] == pytest.approx(2 * cut.ploidy)
    assert lines["deep_deletion"]["value"] == 0.5
    assert "custom" not in lines["gain"]["label"]


def test_header_facts_name_the_sample_and_validation(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile(label="T1"))
    h = header_facts(inp)
    assert h["sample"] == "T1" and h["build"] == "hg38"
    assert "disagrees (ABSOLUTE)" in h["wgd"] and h["custom"] == ""


def test_allele_data_detection(tmp_path: Path) -> None:
    assert has_allele_data(figure_input(tmp_path / "a", focal_profile()))
    assert not has_allele_data(figure_input(tmp_path / "b", focal_profile(alleles=False)))


def _cut(**kw: float | None) -> Cutoffs:
    base = {"ploidy": 2.0, "baseline": 2, "gain": 2.5, "loss": 1.5, "amplification": 4.0}
    return Cutoffs(**{"deep": 0.5, **base, **kw})  # type: ignore[arg-type]


def test_class_boundaries() -> None:
    cut = _cut()
    assert _class(4.0, "1", cut) == "amplification"
    assert _class(0.49, "1", cut) == "deep_deletion"
    assert _class(0.5, "1", cut) == "loss"
    assert _class(2.5, "1", cut) == "gain"
    assert _class(2.49, "1", cut) == "neutral"
    assert _class(1.5, "1", cut) == "loss"
    assert _class(1.51, "1", cut) == "neutral"
    assert _class(3.0, "X", cut) == "not_assessed"
    assert _class(4.0, "X", cut) == "amplification"
    assert _class(0.1, "X", cut) == "deep_deletion"


def test_segment_colours_follow_the_drawn_lines(tmp_path: Path) -> None:
    prof = make_profile(
        [("1", 1, 1000, 2.0, 1, 1), ("2", 1, 1000, 2.5, 2, 0.5), ("3", 1, 1000, 1.5, 1, 0.5)],
        label="edge",
    )
    rows = segment_rows(figure_input(tmp_path, prof), resolve_options({}, {}))
    cls = {r["chromosome"]: r["cls"] for r in rows}
    assert cls == {"1": "neutral", "2": "gain", "3": "loss"}


def test_caller_supplied_ploidy_sets_the_amplification_line(tmp_path: Path) -> None:
    prof = make_profile([("1", 1, 1000, 3.0, 2, 1), ("2", 1, 1000, 3.0, 2, 1)], ploidy=3.0)
    inp = figure_input(tmp_path, prof)
    cut = cutoffs(inp)
    assert cut.ploidy == 3.0 and cut.baseline == 3
    lines = {r["name"]: r for r in reference_lines(inp)}
    assert lines["amplification"]["value"] == pytest.approx(6.0)


def test_custom_parameters_move_the_lines_and_are_labelled(tmp_path: Path) -> None:
    params = resolve_user_params({"arm.gain_offset": 1.0, "gene.amp_ploidy_factor": 3})
    results, bundle = run_analysis_with_evidence(
        focal_profile(), default_tools(FakeBackend()), params=params
    )
    out = tmp_path / "o"
    out.mkdir()
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    inp = load_figure_input(out / "results.json")
    lines = {r["name"]: r for r in reference_lines(inp)}
    assert lines["gain"]["value"] == 3.0 and "(custom)" in lines["gain"]["label"]
    assert lines["amplification"]["value"] == pytest.approx(3 * cutoffs(inp).ploidy)  # type: ignore[operator]
    assert "(custom)" in lines["amplification"]["label"]
    assert "(custom)" not in lines["loss"]["label"]
    assert header_facts(inp)["custom"] == "custom parameters"
    rows = segment_rows(inp, resolve_options({}, {}))
    assert all(r["cls"] != "gain" for r in rows if r["total_cn"] < 3.0)


def test_chromosome_y_is_not_assessed_like_x() -> None:
    cut = _cut()
    assert _class(1.0, "Y", cut) == "not_assessed"
    assert _class(3.0, "Y", cut) == "not_assessed"


def test_colour_rule_names_the_dashed_lines_only_when_drawn() -> None:
    assert "(the dashed lines)" in colour_rule(True)
    assert "dashed" not in colour_rule(False)
    assert "gain and loss not assessed on chromosomes X and Y" in colour_rule(False)


def test_figure_tables_reports_an_unconvertible_cell_as_damaged(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    segs = [
        {**r, "total_cn": "lots"} if i == 0 else r
        for i, r in enumerate(inp.bundle.tables["segments"])
    ]
    bad = FigureInput(
        inp.results,
        inp.bundle.model_copy(update={"tables": {**inp.bundle.tables, "segments": segs}}),
    )
    with pytest.raises(FigureError) as e:
        figure_tables(bad, resolve_options({}, {}))
    assert e.value.kind == "damaged" and str(e.value).startswith("the evidence files look damaged")


def test_segment_rows_carry_plain_state_words(tmp_path: Path) -> None:
    rows = segment_rows(figure_input(tmp_path, focal_profile()), resolve_options({}, {}))
    by = {r["cls"]: r["state_text"] for r in rows}
    assert by["deep_deletion"] == "deep deletion"
    assert by["not_assessed"] == "not assessed (X/Y, sex unknown)"


def test_gene_status_words_are_tied_to_their_calls(tmp_path: Path) -> None:
    """Two words side by side ("not validated, validated") say nothing: name the calls."""
    text = regions_validation(figure_input(tmp_path, focal_profile()))
    genes = text.partition("gene calls: ")[2]
    assert "amplification - calculated correctly" in genes and "deep deletion" in genes
    assert "not validated, validated" not in genes
