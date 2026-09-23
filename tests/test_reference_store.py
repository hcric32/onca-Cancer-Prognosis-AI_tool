import pandas as pd
import pytest

from onca.analysis import run_analysis
from onca.reference.store import ReferenceManifest, ReferenceStore, compare_results
from onca.tools.genome_state import PloidyTool, WgdTool
from tests.helpers import uniform_profile


def make_store() -> ReferenceStore:
    rows = [
        {"case": f"B{i}", "cancer_type": "BRCA", "feature": "ploidy.ploidy", "value": float(v)}
        for i, v in enumerate([2, 2, 3, 4])
    ] + [
        {"case": f"O{i}", "cancer_type": "OV", "feature": "ploidy.ploidy", "value": 3.0}
        for i in range(40)
    ]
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
    c = make_store().percentile("ploidy.ploidy", 2.0, "BRCA")
    assert c is not None
    assert c.percentile == pytest.approx(25.0)  # (0 below + 0.5*2 equal)/4
    assert c.cohort_size == 4
    assert c.small_cohort is True


def test_pancancer_and_unknown() -> None:
    s = make_store()
    pan = s.percentile("ploidy.ploidy", 3.0, "PANCAN")
    assert pan is not None and pan.cohort_size == 44 and pan.small_cohort is False
    assert s.percentile("ploidy.ploidy", 3.0, "LUAD") is None
    assert s.percentile("no.such", 1.0, "BRCA") is None


def test_compare_results_orders_cancer_type_then_pancan() -> None:
    res = run_analysis(uniform_profile(1, 1), [PloidyTool(), WgdTool()], cancer_type="BRCA")
    comps = compare_results(res, make_store())
    assert [(c.feature, c.cancer_type) for c in comps] == [
        ("ploidy.ploidy", "BRCA"),
        ("ploidy.ploidy", "PANCAN"),
    ]
