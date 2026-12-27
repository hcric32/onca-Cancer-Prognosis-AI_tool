from pathlib import Path

import pytest

from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.evidence.explain import validation_word
from onca.figures.data import (
    GAIN_SIGN,
    LOSS_SIGN,
    FigureError,
    FigureInput,
    Gap,
    _findings,
    arm_rows,
    gene_rows,
    load_figure_input,
    parse_zoom,
    region_rows,
    zoom_rows,
    zoom_window,
)
from onca.figures.options import resolve_options
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.models import TumourProfile
from onca.params import resolve_user_params
from onca.precision import display
from onca.results import write_results
from onca.tools.base import ToolStatus
from onca.tools.registry import default_tools
from onca.validation_wording import short_label
from tests.figures.helpers import figure_input, focal_profile
from tests.helpers import SegmentSpec, busy_profile, make_profile
from tests.test_cin_signatures import FakeBackend

DEFAULT = resolve_options({}, {})


def test_arms_carry_call_percent_and_flags(tmp_path: Path) -> None:
    rows = arm_rows(figure_input(tmp_path, busy_profile()))
    assert not isinstance(rows, Gap)
    assert len(rows) >= 39 - 5  # acrocentric p arms may be absent
    one = rows[0]
    assert {"arm", "side", "call", "pct_text", "borderline", "changes"} <= set(one)
    assert one["call"] in {"gain", "loss", "neutral", "not_called"}
    assert one["side"] in {"p", "q"}


def test_regions_and_genes_match_the_bundle(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    regions = region_rows(inp, DEFAULT)
    assert not isinstance(regions, Gap)
    types = {r["type"] for r in regions}
    assert types == {"amplification", "deep_deletion"}
    genes = gene_rows(inp, DEFAULT)
    assert not isinstance(genes, Gap)
    by = {g["symbol"]: g for g in genes}
    assert by["CCND1"]["state"] == "amplification" and by["CCND1"]["label"] is True
    assert by["CDKN2A"]["state"] == "deep_deletion"
    assert by["CCND1"]["region_id"] in {r["region_id"] for r in regions}


def test_gene_selection_option(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    amp_only = gene_rows(inp, resolve_options({}, {"fig.genes": "amplified"}))
    assert not isinstance(amp_only, Gap)
    assert {g["state"] for g in amp_only} == {"amplification"}
    assert gene_rows(inp, resolve_options({}, {"fig.genes": "none"})) == []


def test_label_thinning_keeps_the_most_extreme(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    rows = gene_rows(inp, resolve_options({}, {"fig.max_gene_labels": "1"}))
    assert not isinstance(rows, Gap)
    per_chrom: dict[str, int] = {}
    for g in rows:
        per_chrom[g["chromosome"]] = per_chrom.get(g["chromosome"], 0) + int(g["label"])
    assert max(per_chrom.values()) == 1


def test_no_regions_called_is_an_empty_list(tmp_path: Path) -> None:
    assert region_rows(figure_input(tmp_path, busy_profile()), DEFAULT) == []


def test_skipped_tool_becomes_a_labelled_gap(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    r = inp.results.tool_results["aneuploidy"]
    skipped = r.model_copy(update={"status": ToolStatus.SKIPPED, "reason": "too few arms"})
    results = inp.results.model_copy(
        update={"tool_results": {**inp.results.tool_results, "aneuploidy": skipped}}
    )
    gap = arm_rows(FigureInput(results, inp.bundle))
    assert isinstance(gap, Gap) and gap.message == "arm calls not available: too few arms"


@pytest.mark.parametrize(
    ("words", "kind", "target"),
    [
        (["chr11"], "chromosome", "11"),
        (["X"], "chromosome", "X"),
        (["region", "r1"], "region", "r1"),
    ],
)
def test_parse_zoom(words: list[str], kind: str, target: str) -> None:
    z = parse_zoom(words)
    assert (z.kind, z.target) == (kind, target)


def test_zoom_region_pads_and_lists_all_genes(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    regions = region_rows(inp, DEFAULT)
    assert not isinstance(regions, Gap)
    amp = next(r for r in regions if r["type"] == "amplification")
    w = zoom_window(inp, parse_zoom(["region", amp["region_id"]]))
    assert w.chromosome == "11" and w.start < amp["start"] and w.end > amp["end"]
    rows = zoom_rows(inp, w, DEFAULT)
    assert "CCND1" in {g["symbol"] for g in rows["genes"]}
    assert all(w.start <= s["x2"] and s["x"] <= w.end for s in rows["segments"])


def test_unknown_zoom_target_lists_choices(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    with pytest.raises(FigureError) as e:
        zoom_window(inp, parse_zoom(["chr99"]))
    assert e.value.kind == "zoom" and "chr1" in str(e.value)
    with pytest.raises(FigureError) as e2:
        zoom_window(inp, parse_zoom(["region", "nope"]))
    assert "onca explain" in str(e2.value)


def _custom_gene_input(tmp_path: Path) -> FigureInput:
    params = resolve_user_params({"gene.amp_ploidy_factor": 3})
    results, bundle = run_analysis_with_evidence(
        focal_profile(), default_tools(FakeBackend()), params=params
    )
    out = tmp_path / "c"
    out.mkdir()
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    return load_figure_input(out / "results.json")


def _first_arm(inp: FigureInput, call: str) -> dict[str, str]:
    return next(r for r in inp.bundle.tables["arms"] if r["call"] == call)


def _arm_changes_profile() -> TumourProfile:
    b = GenomeBuild.GRCH38
    specs: list[SegmentSpec] = []
    for c in AUTOSOMES:
        n = chromosome_length(b, c)
        cn = 4.0 if c == "1" else 1.0 if c == "2" else 2.0
        specs.append((c, 1, n, cn, None, None))
    return make_profile(specs, build=b, label="arms")


def test_arm_percentage_is_the_deciding_fraction(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, _arm_changes_profile())
    rows = arm_rows(inp)
    assert not isinstance(rows, Gap)
    by = {r["arm"]: r for r in rows}
    for call, col, word in (
        ("gain", "gained_fraction", "gained"),
        ("loss", "lost_fraction", "lost"),
    ):
        raw = _first_arm(inp, call)
        row = by[raw["arm"]]
        assert row["pct"] == display("fraction", float(raw[col]))
        assert row["pct_text"] == (GAIN_SIGN if call == "gain" else LOSS_SIGN) + row["pct"]
        assert f"{row['pct']} of the arm {word}" in row["tooltip"]


def test_arm_borderline_flag_matches_its_row(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, busy_profile())
    rows = arm_rows(inp)
    assert not isinstance(rows, Gap)
    by = {r["arm"]: r for r in rows}
    for raw in inp.bundle.tables["arms"]:
        assert by[raw["arm"]]["borderline"] is (raw["borderline"] == "true")


def test_low_coverage_arm_has_no_percentage(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, busy_profile())
    arms = [
        {**r, "margin": "", "call": "not_called", "borderline": ""} if i == 0 else r
        for i, r in enumerate(inp.bundle.tables["arms"])
    ]
    patched = FigureInput(
        inp.results,
        inp.bundle.model_copy(update={"tables": {**inp.bundle.tables, "arms": arms}}),
    )
    rows = arm_rows(patched)
    assert not isinstance(rows, Gap)
    assert rows[0]["pct_text"] == ""
    assert "not called (coverage below the minimum)" in rows[0]["tooltip"]


def test_gene_tooltips_carry_the_validation_word(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    word = validation_word(_findings(inp)["gene:CCND1"])
    genes = gene_rows(inp, DEFAULT)
    assert not isinstance(genes, Gap)
    ccnd1 = next(g for g in genes if g["symbol"] == "CCND1")
    assert ccnd1["tooltip"].endswith(f"({short_label(word)})")
    w = zoom_window(inp, parse_zoom(["chr11"]))
    zg = next(g for g in zoom_rows(inp, w, DEFAULT)["genes"] if g["symbol"] == "CCND1")
    assert zg["tooltip"].endswith(f"({short_label(word)})") and zg["label"].endswith(
        f", {short_label(word)})"
    )


def test_custom_gene_parameter_shows_in_gene_text(tmp_path: Path) -> None:
    inp = _custom_gene_input(tmp_path)
    genes = gene_rows(inp, resolve_options({}, {"fig.genes": "changed"}))
    assert not isinstance(genes, Gap) and genes
    phrase = "custom settings, which no check covers"
    assert all(phrase in g["tooltip"] for g in genes)
    w = zoom_window(inp, parse_zoom(["chr11"]))
    zg = zoom_rows(inp, w, DEFAULT)["genes"]
    assert zg and all(phrase in g["tooltip"] and phrase in g["label"] for g in zg)


def _neutral_arm_input(tmp_path: Path) -> tuple[FigureInput, str]:
    inp = figure_input(tmp_path, busy_profile())
    arms = list(inp.bundle.tables["arms"])
    i = next(i for i, r in enumerate(arms) if r["margin"])
    arms[i] = {**arms[i], "call": "neutral", "gained_fraction": "0.1", "lost_fraction": "0.55"}
    patched = FigureInput(
        inp.results,
        inp.bundle.model_copy(update={"tables": {**inp.bundle.tables, "arms": arms}}),
    )
    return patched, arms[i]["arm"]


def test_neutral_arm_shows_no_tile_text_and_says_which_way_in_hover(tmp_path: Path) -> None:
    inp, arm = _neutral_arm_input(tmp_path)
    rows = arm_rows(inp)
    assert not isinstance(rows, Gap)
    row = next(r for r in rows if r["arm"] == arm)
    assert row["pct_text"] == ""
    assert "neutral, 55% of the arm lost" in row["tooltip"]


def test_unknown_region_lists_ten_ids_and_how_many_more(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    template = inp.bundle.tables["regions"][0]
    many = [{**template, "region_id": f"r{i:02d}"} for i in range(13)]
    patched = FigureInput(
        inp.results,
        inp.bundle.model_copy(update={"tables": {**inp.bundle.tables, "regions": many}}),
    )
    with pytest.raises(FigureError) as e:
        zoom_window(patched, parse_zoom(["region", "nope"]))
    msg = str(e.value)
    assert "r00, r01" in msg and "r09 and 3 more" in msg and "r10" not in msg
    assert "onca explain <results.json> --list" in msg


def test_damaged_region_cell_in_zoom_is_a_damaged_figure_error(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    regions = [{**r, "start": "x"} for r in inp.bundle.tables["regions"]]
    patched = FigureInput(
        inp.results,
        inp.bundle.model_copy(update={"tables": {**inp.bundle.tables, "regions": regions}}),
    )
    with pytest.raises(FigureError) as e:
        zoom_window(patched, parse_zoom(["region", regions[0]["region_id"]]))
    assert e.value.kind == "damaged"


def test_zoom_region_shading_carries_the_validation_word(tmp_path: Path) -> None:
    inp = figure_input(tmp_path, focal_profile())
    w = zoom_window(inp, parse_zoom(["chr11"]))
    region = zoom_rows(inp, w, DEFAULT)["regions"][0]
    word = validation_word(_findings(inp)[f"region:{region['region_id']}"])
    assert region["title"].startswith("amplification region chr11:")
    assert region["title"].endswith(f"({short_label(word)})")
