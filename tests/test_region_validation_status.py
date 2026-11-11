"""Region findings read their own status keys (gene_cn.regions.<call>), not the gene call keys."""

from __future__ import annotations

from pathlib import Path

import pytest

from onca import validation_status as vs
from onca.agent.reruns import save_run
from onca.analysis import CUSTOM_PARAMS_FLAG
from onca.evidence.build import live_failed_checks
from onca.figures.data import load_figure_input
from onca.tools.base import INPUT_OUTSIDE_VALIDATION
from tests.helpers import patch_unvalidated, patch_validated
from tests.test_gene_cn_validation_by_call import _region_with, _run

AMP = "gene_cn.regions.amplification"


def test_region_keys_present_not_validated() -> None:
    s = vs.load_validation_status()
    assert vs.REGION_CALL_KEYS == {
        "amplification": AMP,
        "deep_deletion": "gene_cn.regions.deep_deletion",
    }
    for key in vs.REGION_CALL_KEYS.values():
        assert s[key].validated is False


def test_region_finding_reads_region_key(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_unvalidated(monkeypatch, "gene_cn.amplification")
    patch_validated(monkeypatch, AMP)
    _, bundle = _run()
    assert _region_with(bundle, "ERBB2").validation.validated is True


def test_region_unvalidated_by_default_even_if_gene_amplification_validated() -> None:
    _, bundle = _run()
    assert vs.feature_validated("gene_cn.amplification")
    assert _region_with(bundle, "ERBB2").validation.validated is False


def test_sex_chromosome_region_not_validated(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_validated(monkeypatch, AMP)
    assert vs.region_result_validated([], "amplification", "7", ["EGFR"])
    for chrom in ("X", "Y", "23", ""):
        assert not vs.region_result_validated([], "amplification", chrom, ["EGFR"])
    assert vs.SEX_CHROMOSOME_REGION_NOTE == "no check covers sex-chromosome regions"


def test_custom_params_region_not_validated(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_validated(monkeypatch, AMP)
    assert not vs.region_result_validated([CUSTOM_PARAMS_FLAG], "amplification", "7", [])
    assert not vs.region_result_validated([INPUT_OUTSIDE_VALIDATION], "amplification", "7", [])
    assert not vs.region_result_validated([], "gain", "7", [])
    _, bundle = _run(params={"gene_cn": {"region.max_gap": 250_000}})
    assert _region_with(bundle, "ERBB2").validation.validated is False


def test_call_note_mentions_regions() -> None:
    note = vs.gene_cn_call_note()
    assert "Amplification and deep-deletion regions are not validated" in note
    assert (
        "Regions are judged against an independent recount from ABSOLUTE segments; "
        "gene calls against GISTIC." in note
    )


def test_saved_region_finding_loads(tmp_path: Path) -> None:
    results, bundle = _run()
    path = save_run(tmp_path / "run", results, bundle)
    loaded = load_figure_input(path)
    regions = [f for f in loaded.bundle.findings if f.id.startswith("region:")]
    assert regions
    for f in regions:
        live_failed_checks(f, loaded.bundle)
