from pathlib import Path

import pandas as pd
import pytest

from onca import validation_status
from onca.analysis import run_analysis
from onca.errors import ReferenceDataError
from onca.genome import AUTOSOMES
from onca.reference.store import (
    ReferenceManifest,
    ReferenceStore,
    comparable_features,
    compare_results,
    is_comparable_feature,
    suggest_cancer_type,
    unknown_cancer_type_warning,
)
from onca.tools.aneuploidy import AneuploidyTool
from onca.tools.genome_state import PloidyTool, WgdTool
from onca.tools.registry import default_tools
from tests.helpers import busy_profile, make_profile, uniform_profile
from tests.test_cin_signatures import FakeBackend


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


def test_run_analysis_with_reference_populates_comparisons() -> None:
    res = run_analysis(
        uniform_profile(1, 1), [PloidyTool(), WgdTool()], cancer_type="brca", reference=make_store()
    )
    assert res.cancer_type_in_reference is True
    assert [(c.feature, c.cancer_type) for c in res.reference_comparisons] == [
        ("ploidy.ploidy", "BRCA"),
        ("ploidy.ploidy", "PANCAN"),
    ]


def test_unknown_cancer_type_falls_back_to_pancancer() -> None:
    res = run_analysis(
        uniform_profile(1, 1), [PloidyTool()], cancer_type="breast", reference=make_store()
    )
    assert res.cancer_type == "BREAST"
    assert res.cancer_type_in_reference is False
    assert [c.cancer_type for c in res.reference_comparisons] == ["PANCAN"]


def test_cancer_type_in_reference_is_none_without_reference() -> None:
    res = run_analysis(uniform_profile(1, 1), [PloidyTool()], cancer_type="BRCA")
    assert res.cancer_type_in_reference is None


def test_pancan_requested_directly_is_not_duplicated() -> None:
    res = run_analysis(
        uniform_profile(1, 1), [PloidyTool()], cancer_type="pancan", reference=make_store()
    )
    assert res.cancer_type_in_reference is True
    assert [c.cancer_type for c in res.reference_comparisons] == ["PANCAN"]


@pytest.mark.parametrize(
    ("raw", "expected"),
    [
        ("breast", "BRCA"),
        ("Breast cancer", "BRCA"),
        ("prostate", "PRAD"),
        ("lung adenocarcinoma", "LUAD"),
        ("kidney clear cell", "KIRC"),
        ("BRAC", "BRCA"),
        ("ov ", "OV"),
        ("zzzz", None),
    ],
)
def test_suggest_cancer_type(raw: str, expected: str | None) -> None:
    codes = ["BRCA", "OV", "PRAD", "LUAD", "LUSC", "KIRC"]
    assert suggest_cancer_type(raw, codes) == expected


def test_comparable_features_includes_aneuploidy_score_but_not_arm_calls() -> None:
    res = run_analysis(busy_profile(), [AneuploidyTool()], cancer_type="BRCA")
    features = comparable_features(res)
    assert "aneuploidy.score" in features
    assert not any(f.startswith("aneuploidy.arm_call.") for f in features)


def test_unknown_cancer_type_warning_lists_codes_and_suggestion() -> None:
    message = unknown_cancer_type_warning("breast", make_store())
    assert "BREAST" in message
    assert "did you mean BRCA?" in message
    assert "BRCA, OV" in message
    assert "pan-cancer" in message


def test_comparison_carries_validation_caveat(monkeypatch: pytest.MonkeyPatch) -> None:
    status = dict(validation_status.load_validation_status())
    status["ploidy"] = validation_status.FeatureStatus(
        validated=True, evidence="test", date="2026-01-01", caveat="Callers disagree."
    )
    status["cin_signatures.CX1"] = validation_status.FeatureStatus(
        validated=False, evidence="test", date="2026-01-01"
    )
    monkeypatch.setattr(validation_status, "load_validation_status", lambda: status)
    s = make_store()
    c = s.percentile("ploidy.ploidy", 2.0, "BRCA", source_result_id="r")
    assert c is not None and c.caveat == "Callers disagree." and c.validated is True
    cx = s.percentile("cin_signatures.CX1", 0.25, "BRCA", source_result_id="r")
    assert cx is not None and cx.caveat is None


def test_feature_level_status_reaches_comparison(monkeypatch: pytest.MonkeyPatch) -> None:
    status = dict(validation_status.load_validation_status())
    status["ploidy.ploidy"] = validation_status.FeatureStatus(
        validated=False, evidence="test", date="2026-01-01"
    )
    monkeypatch.setattr(validation_status, "load_validation_status", lambda: status)
    c = make_store().percentile("ploidy.ploidy", 2.0, "BRCA", source_result_id="r")
    assert c is not None and c.validated is False


def test_load_reads_only_comparable_features_unless_asked(tmp_path: Path) -> None:
    store = make_store()
    extra = pd.DataFrame(
        [
            {"case": "B0", "cancer_type": "BRCA", "feature": f, "value": 1.0}
            for f in (
                "gene_cn.state.ERBB2",
                "aneuploidy.arm_call.1p",
                "ascat.LOH",
                "ploidy.segment_weighted_ploidy",
                "aneuploidy.score",
            )
        ]
    )
    pd.concat([store.values, extra]).to_parquet(tmp_path / "values.parquet", index=False)
    (tmp_path / "manifest.json").write_text(store.manifest.model_dump_json())
    loaded = set(ReferenceStore.load(tmp_path).values["feature"])
    assert loaded == {
        "ploidy.ploidy",
        "cin_signatures.CX1",
        "cin_signatures.CX7",
        "aneuploidy.score",
    }
    everything = set(ReferenceStore.load(tmp_path, all_features=True).values["feature"])
    assert "gene_cn.state.ERBB2" in everything and "ascat.LOH" in everything


def test_every_comparable_feature_survives_the_load_filter() -> None:
    res = run_analysis(busy_profile(), default_tools(FakeBackend()), cancer_type="BRCA")
    features = comparable_features(res)
    assert any(f.startswith("cin_signatures.") for f in features)
    assert all(is_comparable_feature(f) for f in features)
    assert is_comparable_feature("cin_signatures.CX3")
    assert not is_comparable_feature("gene_cn.state.ERBB2")


def test_no_callable_arm_gives_no_aneuploidy_percentile() -> None:
    """TOOL-3: a sparse file used to be ranked against TCGA with a score of 0."""
    sparse = make_profile([(c, 30_000_001, 32_000_000, 2.0, 1.0, 1.0) for c in AUTOSOMES])
    features = comparable_features(run_analysis(sparse, default_tools(FakeBackend())))
    assert "aneuploidy.score" not in features and "wgii.wgii" in features


@pytest.mark.parametrize("broken", ["values.parquet", "manifest.json"])
def test_unreadable_reference_raises_reference_data_error(tmp_path: Path, broken: str) -> None:
    """REF-5: a cut-off file used to escape as a raw pyarrow or pydantic traceback."""
    store = make_store()
    store.values.to_parquet(tmp_path / "values.parquet", index=False)
    (tmp_path / "manifest.json").write_text(store.manifest.model_dump_json())
    path = tmp_path / broken
    path.write_bytes(path.read_bytes()[:40])
    with pytest.raises(ReferenceDataError, match="onca reference build"):
        ReferenceStore.load(tmp_path)
    with pytest.raises(ReferenceDataError):
        ReferenceStore.load(tmp_path, all_features=True)


@pytest.mark.parametrize(
    ("tool", "param", "prefix"),
    [("wgd", {"wgd.fraction": 0.4}, "wgd."), ("aneuploidy", {"arm.altered_fraction": 0.7}, "aneu")],
)
def test_custom_parameters_give_no_percentile(
    tool: str, param: dict[str, float], prefix: str
) -> None:
    tools = [WgdTool(), AneuploidyTool()]
    default = comparable_features(run_analysis(busy_profile(), tools))
    custom = comparable_features(run_analysis(busy_profile(), tools, params={tool: param}))
    assert any(f.startswith(prefix) for f in default)
    assert not any(f.startswith(prefix) for f in custom)
    assert custom.keys() == {f for f in default if not f.startswith(prefix)}
