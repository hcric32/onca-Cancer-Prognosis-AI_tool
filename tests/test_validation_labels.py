"""The two labels that replace "validated" (spec 2026-12-27, label split), worked out from the
recorded checks."""

from typing import Any

import pytest

from onca import validation_status as vs


def _check(**over: Any) -> vs.RecordedCheck:
    base: dict[str, Any] = {
        "id": "c1",
        "kind": "caller",
        "statement": "s",
        "status": "passed",
        "statistic": "r=1",
        "expected": "r>=0.9",
        "n": 10,
        "run_date": "2026-12-27",
        "source": "docs",
        "tests": "independent",
        "source_name": "ABSOLUTE",
    }
    return vs.RecordedCheck.model_validate({**base, **over})


def _use(monkeypatch: pytest.MonkeyPatch, *checks: vs.RecordedCheck) -> None:
    entry = vs.FeatureStatus(validated=False, evidence="e", date="d", checks=list(checks))
    monkeypatch.setattr(vs, "load_validation_status", lambda: {"x": entry})


# spec section 3, row by row: calculated correctly, independent evidence, its sources
SPEC_TABLE = {
    "ploidy": ("yes", "disagrees", ["ABSOLUTE"]),
    "wgd": ("yes", "disagrees", ["ABSOLUTE"]),
    "cin_signatures": ("yes", "not tested", []),
    "loh": ("yes", "not tested", []),
    "evolution.arm_loh": ("not recorded", "agrees", ["ABSOLUTE"]),
    "aneuploidy": ("not recorded", "agrees", ["Taylor 2018"]),
    "gene_cn.amplification": ("not recorded", "agrees", ["GISTIC"]),
    "wgii": ("not recorded", "agrees", ["ABSOLUTE"]),
    "ploidy.fraction_genome_altered": (
        "not recorded",
        "agrees",
        ["Thorsson 2018 (from ABSOLUTE)", "cBioPortal"],
    ),
    "wgd.fraction_major_cn_ge_2": ("not recorded", "agrees", ["ABSOLUTE"]),
    "subclonal.presence": ("not recorded", "agrees", ["simulated tumours"]),
    "two_hit.likely.tp53_one_copy_wgs": ("yes", "supported in different tumours", ["PCAWG"]),
}
# results that are not validated today: a failed check says "disagrees", never "not tested"
NOT_VALIDATED = {
    "gene_cn.deep_deletion": ("not recorded", "disagrees", ["GISTIC"]),
    "gene_cn.gain_loss": ("not recorded", "not tested", []),
    "gene_cn.regions.amplification": ("not recorded", "disagrees", ["ABSOLUTE"]),
    "gene_cn.regions.deep_deletion": ("not recorded", "disagrees", ["ABSOLUTE"]),
    "subclonal.clonal_fraction": ("not recorded", "disagrees", ["simulated tumours"]),
    "two_hit.likely": ("yes", "disagrees", ["TP53 in TCGA exomes"]),
    "evolution.timing.gain": ("not recorded", "not tested", []),
    "evolution.timing.loss": ("not recorded", "not tested", []),
    "evolution.next_events": ("not recorded", "not tested", []),
}


@pytest.mark.parametrize(("key", "expected"), [*SPEC_TABLE.items(), *NOT_VALIDATED.items()])
def test_packaged_labels(key: str, expected: tuple[str, str, list[str]]) -> None:
    independent = vs.independent_label(key)
    assert (vs.calculation_label(key), independent.answer, independent.sources) == expected


def test_spec_table_covers_every_validated_result() -> None:
    validated = {k for k, v in vs.load_validation_status().items() if v.validated}
    assert set(SPEC_TABLE) == validated


def test_every_packaged_check_is_tagged() -> None:
    for key, entry in vs.load_validation_status().items():
        for c in entry.checks:
            assert c.tests is not None and c.source_name, f"{key}: {c.id} has no tag or source"


def test_owner_exception_does_not_hide_a_disagreement(monkeypatch: pytest.MonkeyPatch) -> None:
    _use(monkeypatch, _check(status="failed", owner_exception="kept by the owner"))
    assert vs.independent_label("x").answer == "disagrees"


def test_one_failed_source_outweighs_passes_and_is_the_one_named(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    _use(monkeypatch, _check(source_name="A"), _check(id="c2", status="failed", source_name="B"))
    label = vs.independent_label("x")
    assert (label.answer, label.sources) == ("disagrees", ["B"])


def test_independent_agreement_is_named_before_support_in_other_tumours(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    _use(
        monkeypatch,
        _check(source_name="A"),
        _check(id="c2", tests="different_tumours", source_name="B"),
    )
    label = vs.independent_label("x")
    assert (label.answer, label.sources) == ("agrees", ["A"])


@pytest.mark.parametrize(
    "over",
    [
        {"tests": "shared_input"},
        {"tests": None},
        {"counts_toward_status": False},
        {"superseded_by": "c2"},
        {"status": "not checked"},
    ],
)
def test_checks_that_support_neither_label(
    monkeypatch: pytest.MonkeyPatch, over: dict[str, Any]
) -> None:
    _use(monkeypatch, _check(**over))
    assert vs.calculation_label("x") == "not recorded"
    assert vs.independent_label("x") == vs.IndependentLabel(answer="not tested", sources=[])


def test_failed_calculation(monkeypatch: pytest.MonkeyPatch) -> None:
    _use(
        monkeypatch,
        _check(tests="calculation"),
        _check(id="c2", tests="calculation", status="failed"),
    )
    assert vs.calculation_label("x") == "no"


def test_failure_in_other_tumours_is_a_disagreement(monkeypatch: pytest.MonkeyPatch) -> None:
    _use(monkeypatch, _check(tests="different_tumours", status="failed", source_name="PCAWG"))
    assert vs.independent_label("x").answer == "disagrees"


def test_feature_without_its_own_entry_uses_its_tool_and_unknown_has_no_support(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    _use(monkeypatch, _check())
    assert vs.independent_label("x.part").answer == "agrees"
    assert vs.independent_label("unknown").answer == "not tested"
    assert vs.calculation_label("unknown") == "not recorded"
