"""A cancer type Onca does not know is never swapped for a guess: every stage uses the type as
given, and an unknown one gets the pan-cancer comparison only."""

from __future__ import annotations

from pathlib import Path

import pytest

from onca.analysis import run_analysis
from onca.results import AnalysisResults, read_results, write_results
from onca.tools.registry import default_tools
from onca.type_panel_display import old_reference_comparisons, panel_markdown, panel_unavailable
from tests.agent.support import small_store
from tests.compare.helpers import base_specs
from tests.helpers import make_profile
from tests.test_cin_signatures import FakeBackend

DOUBLED = make_profile([(c, s, e, 4.0, 2.0, 2.0) for c, s, e, *_ in base_specs()])


def _run(cancer_type: str | None) -> AnalysisResults:
    return run_analysis(
        DOUBLED, default_tools(FakeBackend()), cancer_type=cancer_type, reference=small_store()
    )


@pytest.mark.parametrize(
    "typed", ["RCC", "HCC", "CRC", "NSCLC", "COADREAD", "brain", "breast", "BRAC", "PANCAN"]
)
def test_type_that_is_not_a_code_is_never_replaced(typed: str) -> None:
    res = _run(typed)
    assert res.cancer_type == typed.upper()
    assert res.type_panel is None
    assert res.evolution is not None
    assert res.evolution.status == "labels_only"
    assert res.evolution.cancer_type == typed.upper()
    assert {c.cancer_type for c in res.reference_comparisons} == {"PANCAN"}
    # Every pan-cancer row is still shown, on the page and CLI and in the report.
    assert old_reference_comparisons(res) == res.reference_comparisons
    text = "\n".join(panel_markdown(res))
    assert "percentile of PANCAN" in text
    assert text.count("percentile of PANCAN") == len(res.reference_comparisons) > 0


@pytest.mark.parametrize("typed", ["brca", " BRCA "])
def test_every_stage_uses_the_same_known_type(typed: str) -> None:
    res = _run(typed)
    assert res.cancer_type == "BRCA"
    assert res.type_panel is not None and res.type_panel.cancer_type == "BRCA"
    assert res.evolution is not None and res.evolution.cancer_type == "BRCA"
    assert {c.cancer_type for c in res.reference_comparisons} == {"BRCA", "PANCAN"}


def test_pan_cancer_choice_is_named_as_such() -> None:
    res = _run("PANCAN")
    assert panel_unavailable(res) == (
        "How this tumour compares with TCGA: pan-cancer only (no TCGA cancer type chosen)."
    )
    assert res.evolution is not None and res.evolution.message == (
        "Cancer-type path not available: pan-cancer only (no TCGA cancer type chosen)."
    )


def test_saved_comparison_with_another_type_is_not_shown(tmp_path: Path) -> None:
    """Analyses saved before this fix can hold a comparison with a guessed type."""
    good = _run("BRCA")
    path = tmp_path / "results.json"
    write_results(good.model_copy(update={"cancer_type": "RCC"}), path)
    assert '"cancer_type": "BRCA"' in path.read_text()  # the swapped panel is in the file
    res = read_results(path)
    assert res.type_panel is None
    assert panel_unavailable(res) == (
        "How this tumour compares with TCGA: no TCGA group for cancer type RCC."
    )
    write_results(good, path)
    assert read_results(path).type_panel == good.type_panel
