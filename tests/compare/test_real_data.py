"""Comparison of the pre-registered TCGA tumour pairs (needs ~/onca-data; marked reference).

Asserts structure, not biology: no truth set exists for these pairs. Their copy numbers are
whole numbers, so CIN signatures are withheld; reference percentiles are not compared."""

import json
from pathlib import Path

import pytest
import vl_convert as vlc

from onca.compare.match import VERDICT_TOOLS
from onca.compare.output import build_comparison, write_comparison
from onca.compare.output import comparison_tables as compare_tables
from onca.compare.tumourset import load_tumour_set
from onca.config import data_dir
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.figures.compare_charts import build_comparison_charts
from onca.figures.compare_data import comparison_tables, load_comparison_input
from onca.figures.options import resolve_options
from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from onca.reference.gdc_pairs import PairPick, load_picks
from onca.results import write_results
from onca.tools.registry import default_tools
from tests.test_cin_signatures import FakeBackend

pytestmark = pytest.mark.reference

# Spec §9: the known limits are stated in the output of the check, not only here.
KNOWN_LIMITS = (
    "Real-data comparison check, known limits: it asserts structure, not biology (no truth set "
    "exists for these pairs); the copy numbers are whole numbers, so CIN signatures are "
    "withheld; reference percentiles for these samples come from a different caller run than "
    "the reference cohort and are not part of the comparison."
)


@pytest.fixture(scope="module", autouse=True)
def _state_known_limits(pytestconfig: pytest.Config) -> None:
    reporter = pytestconfig.pluginmanager.get_plugin("terminalreporter")
    if reporter is not None:
        reporter.write_line("")
        reporter.write_line(KNOWN_LIMITS)
    else:
        print(KNOWN_LIMITS)


PICKS = load_picks(Path(__file__).parent / "gdc_pairs.json")
RAW = data_dir() / "validation" / "gdc_pairs"
VERDICTS = {
    "shared",
    "only_in",
    "different",
    "partly_overlapping",
    "shared_split",
    "not_comparable",
    "not_assessed",
}


def analyse(pick: PairPick, sample: str, out: Path) -> Path:
    profile = load_profile(RAW / pick.case / f"{sample}.seg.txt", GenomeBuild.GRCH38)
    results, bundle = run_analysis_with_evidence(
        profile, default_tools(FakeBackend()), cancer_type=pick.cancer_type
    )
    out.mkdir(parents=True)
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    return out / "results.json"


@pytest.mark.parametrize("pick", PICKS, ids=[p.case for p in PICKS])
def test_pair_compares_and_draws(pick: PairPick, tmp_path: Path) -> None:
    primary = analyse(pick, pick.primary.sample, tmp_path / "primary")
    other = analyse(pick, pick.other.sample, tmp_path / "other")
    ts = load_tumour_set([("primary", primary), ("other", other)], "primary", True)
    cf = build_comparison(ts, {"compare.region_overlap": 0.5})
    pair = cf.pairs[0]
    assert {c.verdict for c in pair.comparisons} <= VERDICTS
    for t, side in ((ts.tumours[0], "a"), (ts.tumours[1], "b")):
        findings = t.findings()
        wanted = sorted(
            i
            for i, f in findings.items()
            if i == "wgd"
            or i.split(":")[0] in ("arm", "gene", "region")
            or (i == f.tool and f.status != "ok" and f.tool in VERDICT_TOOLS)
        )
        got = sorted(i for c in pair.comparisons for i in getattr(c, side).finding_ids)
        assert got == wanted  # every finding, tool-level ones included, has exactly one verdict
        # A value tool that did not run or failed has no verdict (values never get one) but
        # its reason is shown in the values, never silently dropped.
        for i, f in findings.items():
            if i == f.tool and f.status != "ok" and f.tool not in VERDICT_TOOLS:
                assert any(t.label in v.note for v in pair.values if v.a is None or v.b is None), i
    for c in pair.comparisons:
        assert (c.confidence is None) == (c.verdict in ("not_comparable", "not_assessed"))
        assert (c.only_in is not None) == (c.verdict == "only_in")
        assert "acquired" not in c.reason.lower()
    tables = compare_tables(cf, ts)
    assert len(tables["arms"]) == sum(c.kind == "arm" for c in pair.comparisons)
    assert len(tables["genes"]) == sum(c.kind == "gene" for c in pair.comparisons)
    assert len(tables["regions"]) == sum(c.kind == "region" for c in pair.comparisons)
    path = write_comparison(cf, tables, tmp_path / "cmp")
    opts = resolve_options({}, {})
    charts = build_comparison_charts(
        comparison_tables(load_comparison_input(path, opts), opts), opts
    )
    assert sorted(charts) == ["fig1", "fig2", "fig3", "fig4", "fig5", "fig6"]
    for chart in charts.values():
        spec = chart.to_dict()
        json.dumps(spec)
        svg = vlc.vegalite_to_svg(spec)
        assert svg.lstrip().startswith("<svg") and len(svg) > 1000
