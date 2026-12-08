"""Figures for the 12 pre-registered eval tumours (needs ~/onca-data; marked reference)."""

import json
from pathlib import Path

import pandas as pd
import pytest
import vl_convert as vlc

from onca.config import data_dir
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.figures.data import (
    Gap,
    figure_tables,
    gene_rows,
    load_figure_input,
    parse_zoom,
    region_rows,
    zoom_window,
)
from onca.figures.options import resolve_options
from onca.figures.render import build_charts
from onca.results import write_results
from onca.tools.registry import default_tools
from tests.agent_eval.cases import ascat_profile, gold_names
from tests.test_cin_signatures import FakeBackend

pytestmark = pytest.mark.reference

RAW = data_dir() / "reference" / "raw" / "ascat_tcga_hg19"


@pytest.mark.parametrize("idx", range(12))
def test_all_figures_draw_and_show_every_call(idx: int, tmp_path: Path) -> None:
    out = tmp_path
    summary = pd.read_csv(RAW / "summary.tsv", sep="\t", dtype={"WGD": str})
    name, ct, _ = gold_names(summary)[idx]
    results, bundle = run_analysis_with_evidence(
        ascat_profile(RAW, summary, name), default_tools(FakeBackend()), cancer_type=ct
    )
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    inp = load_figure_input(out / "results.json")
    opts = resolve_options({}, {"fig.genes": "changed"})
    first = inp.bundle.tables["regions"][:1]
    zoom = ["region", str(first[0]["region_id"])] if first else ["chr1"]
    charts = build_charts(figure_tables(inp, opts, zoom_window(inp, parse_zoom(zoom))), opts)
    assert sorted(charts) == ["fig1", "fig2", "fig3", "fig4", "fig5", "fig6", "fig7", "fig8"]
    for chart in charts.values():
        spec = chart.to_dict()
        json.dumps(spec)  # every chart serialises
        svg = vlc.vegalite_to_svg(spec)
        assert svg.lstrip().startswith("<svg") and len(svg) > 1000  # and renders
    regions = region_rows(inp, opts)
    genes = gene_rows(inp, opts)
    assert not isinstance(regions, Gap) and not isinstance(genes, Gap)
    assert {r["region_id"] for r in regions} == {
        str(r["region_id"]) for r in inp.bundle.tables["regions"]
    }
    amplified = {
        str(r["symbol"]) for r in inp.bundle.tables["genes"] if r["state"] == "amplification"
    }
    assert amplified <= {g["symbol"] for g in genes}
