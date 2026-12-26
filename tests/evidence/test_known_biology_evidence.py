"""Known-biology outcomes on evidence findings: failures shown on the findings they concern."""

from __future__ import annotations

import pytest

from onca import validation_status as vs
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.explain import format_finding
from onca.evidence.model import EvidenceBundle, Finding
from onca.results import AnalysisResults
from onca.tools.registry import default_tools
from tests.compare.helpers import base_specs
from tests.helpers import (
    ERBB2_FAILED,
    busy_profile,
    check_outcome,
    make_profile,
    patch_erbb2_failure,
    patch_known_biology,
)
from tests.test_cin_signatures import FakeBackend


def _run(profile=None, cancer_type: str | None = None) -> tuple[AnalysisResults, EvidenceBundle]:  # type: ignore[no-untyped-def]
    return run_analysis_with_evidence(
        profile or busy_profile(),
        default_tools(FakeBackend()),
        cancer_type=cancer_type,
        created_at="2026-11-03T00:00:00+00:00",
        sensitivity=False,
    )


def _finding(bundle: EvidenceBundle, fid: str) -> Finding:
    return next(f for f in bundle.findings if f.id == fid)


@pytest.mark.parametrize("cancer_type", [None, "LUAD", "BRCA"])
def test_gene_failure_is_on_that_gene_whatever_the_tumour_type(
    monkeypatch: pytest.MonkeyPatch, cancer_type: str | None
) -> None:
    patch_erbb2_failure(monkeypatch)
    results, bundle = _run(cancer_type=cancer_type)
    erbb2 = _finding(bundle, "gene:ERBB2")
    assert erbb2.validation.failed_checks == [ERBB2_FAILED]
    assert erbb2.validation.validated is False
    assert _finding(bundle, "gene:CDKN2A").validation.failed_checks == []
    # Passed outcomes are never listed as failures.
    assert _finding(bundle, "gene:MYC").validation.failed_checks == []
    assert all(f.validation.failed_checks == [] for f in bundle.findings if f.tool != "gene_cn")
    gene_cn = results.tool_results["gene_cn"]
    assert gene_cn.summary.endswith(vs.FAILED_CHECK_NOTE)
    assert vs.NOT_VALIDATED_NOTE in gene_cn.summary  # the usual chain still runs
    assert "method_not_validated" in gene_cn.qc_flags
    assert ERBB2_FAILED in format_finding(erbb2, bundle)
    assert "known-biology" not in format_finding(_finding(bundle, "gene:CDKN2A"), bundle)


def test_region_failure_tool_wide_failure_and_arm_failure(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    patch_known_biology(
        monkeypatch,
        {
            "gene_cn": [
                check_outcome(
                    statement="CCND1 amplification frequency in BRCA",
                    gene="CCND1",
                    cancer_type="BRCA",
                    status="failed",
                ),
                check_outcome(statement="Amplified genes per tumour", status="failed"),
            ],
            "aneuploidy": [
                check_outcome(
                    output="aneuploidy",
                    statement="1p loss in LGG",
                    arm="1p",
                    cancer_type="LGG",
                    status="failed",
                )
            ],
        },
    )
    results, bundle = _run(make_profile(base_specs()))
    region = next(f for f in bundle.findings if f.id.startswith("region:amplification-11-"))
    assert region.validation.failed_checks == [
        "CCND1 amplification frequency in BRCA (BRCA)",
        "Amplified genes per tumour",
    ]
    assert _finding(bundle, "gene:CDKN2A").validation.failed_checks == [
        "Amplified genes per tumour"
    ]
    assert _finding(bundle, "arm:1p").validation.failed_checks == ["1p loss in LGG (LGG)"]
    assert _finding(bundle, "arm:1q").validation.failed_checks == []
    assert _finding(bundle, "aneuploidy_score").validation.failed_checks == []
    assert results.tool_results["aneuploidy"].summary.endswith(vs.FAILED_CHECK_NOTE)


def test_no_outcomes_means_no_failed_checks() -> None:
    _, bundle = _run()
    assert all(f.validation.failed_checks == [] for f in bundle.findings)


def test_feature_failure_reaches_its_finding_and_the_tool_summary(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    patch_known_biology(
        monkeypatch,
        {
            "ploidy.fraction_genome_altered": [
                check_outcome(
                    output="ploidy.fraction_genome_altered",
                    statement="Fraction genome altered higher in OV than THCA",
                    status="failed",
                )
            ]
        },
    )
    results, bundle = _run()
    fga = _finding(bundle, "fga")
    assert fga.validation.validated is False
    assert fga.validation.failed_checks == ["Fraction genome altered higher in OV than THCA"]
    assert _finding(bundle, "ploidy").validation.failed_checks == []
    assert _finding(bundle, "wgd").validation.failed_checks == []
    assert vs.FAILED_CHECK_NOTE in results.tool_results["ploidy"].summary  # caveat follows
    assert "method_not_validated" in results.tool_results["ploidy"].qc_flags


def test_every_feature_status_key_has_a_finding() -> None:
    from onca.evidence.build import finding_feature

    _, bundle = _run()
    # The fake CIN back-end returns only some signatures; a real run has a finding (activity or
    # withheld) for each of CX1-CX17.
    ids = {f.id for f in bundle.findings} | {f"cin:CX{i}" for i in range(1, 18)}
    mapped = {finding_feature(i) for i in ids}
    # Gene and region findings read their call type's key (spec §5.2), whatever calls occur.
    mapped |= set(vs.GENE_CALL_KEYS.values()) | set(vs.REGION_CALL_KEYS.values())
    # evolution.*, subclonal.* and two_hit.* keys belong to their own stages, not to these
    # findings
    features = {
        k
        for k in vs.load_validation_status()
        if "." in k and not k.startswith(("evolution.", "subclonal.", "two_hit."))
    }
    assert features <= mapped


def test_failed_check_note_is_added_after_the_caller_failure_note(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A tool not validated on caller concordance that then fails a known-biology check shows
    both notes (strict rule: a known-biology result never stands in for a caller result)."""
    from onca.evidence.build import _label

    patch_erbb2_failure(monkeypatch)
    tool = next(t for t in default_tools(FakeBackend()) if t.name == "gene_cn")
    base = _run()[0].tool_results["gene_cn"].model_copy(update={"summary": "Base.", "qc_flags": []})
    out = _label(tool, base, {})
    assert out.summary == "Base." + vs.NOT_VALIDATED_NOTE + vs.FAILED_CHECK_NOTE
    assert out.qc_flags.count("method_not_validated") == 1


def test_saved_bundle_shows_saved_and_current_failures_without_being_rewritten(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from onca.evidence.build import live_failed_checks

    _, bundle = _run()  # saved with no failures
    erbb2 = _finding(bundle, "gene:ERBB2")
    assert erbb2.validation.failed_checks == []
    patch_erbb2_failure(monkeypatch)
    assert live_failed_checks(erbb2, bundle) == [ERBB2_FAILED]
    assert ERBB2_FAILED in format_finding(erbb2, bundle)
    assert erbb2.validation.failed_checks == []  # the saved finding is untouched
    assert live_failed_checks(_finding(bundle, "gene:CDKN2A"), bundle) == []
    # A failure frozen into the bundle is kept when it is no longer failing.
    _, failed_bundle = _run()
    saved = _finding(failed_bundle, "gene:ERBB2")
    saved = saved.model_copy(
        update={"validation": saved.validation.model_copy(update={"failed_checks": ["old (X)"]})}
    )
    assert live_failed_checks(saved, failed_bundle) == ["old (X)", ERBB2_FAILED]


def test_finding_with_a_feature_key_takes_the_features_validation_status() -> None:
    """fga and wgd findings are not validated while their features are not, whatever the tool's
    status (FGA used to show as validated through the ploidy tool)."""
    _, bundle = _run()
    for fid, feature in (
        ("fga", "ploidy.fraction_genome_altered"),
        ("wgd", "wgd.fraction_major_cn_ge_2"),
    ):
        f = _finding(bundle, fid)
        assert f.validation.validated is vs.feature_validated(feature), fid


def test_feature_finding_follows_the_feature_entry_not_the_tool(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    status = vs.load_validation_status()
    patched = dict(status)
    patched["ploidy"] = status["ploidy"].model_copy(update={"validated": True})
    patched["ploidy.fraction_genome_altered"] = status["ploidy.fraction_genome_altered"].model_copy(
        update={"validated": False}
    )
    monkeypatch.setattr(vs, "load_validation_status", lambda: patched)
    _, bundle = _run()
    assert _finding(bundle, "fga").validation.validated is False
    patched["ploidy.fraction_genome_altered"] = patched[
        "ploidy.fraction_genome_altered"
    ].model_copy(update={"validated": True})
    _, bundle = _run()
    assert _finding(bundle, "fga").validation.validated is True
