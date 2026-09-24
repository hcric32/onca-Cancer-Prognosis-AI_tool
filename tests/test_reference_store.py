from pathlib import Path

import pandas as pd
import pytest

from onca.analysis import run_analysis
from onca.errors import ReferenceDataError
from onca.reference.store import ReferenceManifest, ReferenceStore, compare_results
from onca.tools.genome_state import PloidyTool, WgdTool
from tests.helpers import uniform_profile


def make_store() -> ReferenceStore:
    rows = (
        [
            {"case": f"B{i}", "cancer_type": "BRCA", "feature": "ploidy.ploidy", "value": float(v)}
            for i, v in enumerate([2, 2, 3, 4])
        ]
        + [
            {"case": f"O{i}", "cancer_type": "OV", "feature": "ploidy.ploidy", "value": 3.0}
            for i in range(40)
        ]
        + [
            {"case": f"B{i}", "cancer_type": "BRCA", "feature": "cin_signatures.CX1", "value": v}
            for i, v in enumerate([0.1, 0.2, 0.3, 0.4])
        ]
        + [
            {"case": f"B{i}", "cancer_type": "BRCA", "feature": "cin_signatures.CX7", "value": 0.0}
            for i in range(4)
        ]
    )
    manifest = ReferenceManifest(
        cohort="test",
        version="1",
        onca_version="0.1.0",
        built_at="2026-01-01",
        sources={},
        n_cases=44,
    )
    return ReferenceStore(pd.DataFrame(rows), manifest)


def test_mid_rank_percentile() -> None:
    c = make_store().percentile("ploidy.ploidy", 2.0, "BRCA", source_result_id="ploidy:x")
    assert c is not None
    assert c.percentile == pytest.approx(25.0)  # (0 below + 0.5*2 equal)/4
    assert c.cohort_size == 4
    assert c.small_cohort is True
    assert c.validated is True
    assert c.source_result_id == "ploidy:x"


def test_pancancer_and_unknown() -> None:
    s = make_store()
    pan = s.percentile("ploidy.ploidy", 3.0, "PANCAN", source_result_id="r")
    assert pan is not None and pan.cohort_size == 44 and pan.small_cohort is False
    assert s.percentile("ploidy.ploidy", 3.0, "LUAD", source_result_id="r") is None
    assert s.percentile("no.such", 1.0, "BRCA", source_result_id="r") is None


def test_cin_signature_comparisons_are_marked_unvalidated() -> None:
    c = make_store().percentile("cin_signatures.CX1", 0.25, "BRCA", source_result_id="r")
    assert c is not None
    assert c.validated is False


def test_zero_variance_reference_is_suppressed() -> None:
    s = make_store()
    assert s.percentile("cin_signatures.CX7", 0.0, "BRCA", source_result_id="r") is None
    assert s.percentile("cin_signatures.CX7", 0.5, "PANCAN", source_result_id="r") is None
    # A constant cohort for one cancer type is suppressed even when pan-cancer varies.
    assert s.percentile("ploidy.ploidy", 3.0, "OV", source_result_id="r") is None


def test_compare_results_orders_cancer_type_then_pancan() -> None:
    res = run_analysis(uniform_profile(1, 1), [PloidyTool(), WgdTool()], cancer_type="BRCA")
    comps = compare_results(res, make_store())
    assert [(c.feature, c.cancer_type) for c in comps] == [
        ("ploidy.ploidy", "BRCA"),
        ("ploidy.ploidy", "PANCAN"),
    ]
    assert {c.source_result_id for c in comps} == {res.tool_results["ploidy"].result_id}


def test_load_with_manifest_but_no_values_is_a_clear_error(tmp_path: Path) -> None:
    store = make_store()
    (tmp_path / "manifest.json").write_text(store.manifest.model_dump_json())
    with pytest.raises(ReferenceDataError, match=r"values\.parquet"):
        ReferenceStore.load(tmp_path)


def test_results_record_reference_manifest() -> None:
    store = make_store()
    res = run_analysis(uniform_profile(1, 1), [PloidyTool()], cancer_type="BRCA", reference=store)
    assert res.reference == store.manifest
    assert run_analysis(uniform_profile(1, 1), [PloidyTool()]).reference is None
