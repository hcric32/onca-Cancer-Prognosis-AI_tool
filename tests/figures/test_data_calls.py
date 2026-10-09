from pathlib import Path

import pytest

from onca.figures.data import (
    FigureError,
    FigureInput,
    Gap,
    arm_rows,
    gene_rows,
    parse_zoom,
    region_rows,
    zoom_rows,
    zoom_window,
)
from onca.figures.options import resolve_options
from onca.tools.base import ToolStatus
from tests.figures.helpers import figure_input, focal_profile
from tests.helpers import busy_profile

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
