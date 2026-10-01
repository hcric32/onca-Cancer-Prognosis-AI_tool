"""The results.json contract relied on by M1b (agent) and M1c (UI) while schema_version is "1"."""

from pathlib import Path

from onca.analysis import run_analysis
from onca.results import AnalysisResults, results_json_schema
from onca.tools.aneuploidy import AneuploidyTool
from onca.tools.cin_signatures import CinSignatureTool
from onca.tools.gene_cn import GeneCnTool
from onca.tools.genome_state import PloidyTool, WgdTool
from onca.tools.loh import LohTool
from onca.tools.wgii import WgiiTool
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend

SCHEMA_PATH = Path(__file__).parents[1] / "docs" / "contracts" / "results.schema.json"

GOLDEN_DATA_KEYS = {
    "ploidy": {
        "ploidy",
        "ploidy_source",
        "segment_weighted_ploidy",
        "fraction_genome_altered",
        "purity",
        "autosomal_coverage",
    },
    "wgd": {"wgd", "fraction_major_cn_ge_2", "criterion"},
    "aneuploidy": {"score", "arms_called", "calls", "gained_arms", "lost_arms"},
    "gene_cn": {"panel_version", "genes", "amplified", "deep_deleted", "not_covered"},
    "loh": {"loh_fraction", "homdel_regions", "homdel_size_bp", "homdel_fraction"},
    "wgii": {"wgii", "chromosomes_used"},
    # "withheld" is present because the golden profile's copy number is whole-number.
    "cin_signatures": {"backend", "activities", "licence_notice", "withheld"},
}


def test_committed_schema_matches_model() -> None:
    assert SCHEMA_PATH.exists(), "Generate it with `pixi run schema`."
    assert SCHEMA_PATH.read_text() == results_json_schema(), (
        "AnalysisResults changed: regenerate docs/contracts/results.schema.json with "
        "`pixi run schema` (and bump schema_version if the change is breaking)."
    )


def test_tool_data_keys_are_stable() -> None:
    tools = [
        PloidyTool(),
        WgdTool(),
        AneuploidyTool(),
        GeneCnTool(),
        LohTool(),
        WgiiTool(),
        CinSignatureTool(FakeBackend()),
    ]
    res = run_analysis(busy_profile(), tools, cancer_type="BRCA")
    assert {name: set(r.data) for name, r in res.tool_results.items()} == GOLDEN_DATA_KEYS


def test_sample_label_is_documented_as_sensitive() -> None:
    description = AnalysisResults.model_fields["sample_label"].description or ""
    assert "sensitive" in description.lower()
    assert "pseudonymis" in description.lower()
