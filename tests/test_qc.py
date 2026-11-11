"""Input-quality (QC) verdict: registry, roll-up and the first three checks."""

from __future__ import annotations

from onca.genome import AUTOSOMES, chromosome_length
from onca.models import TumourProfile
from onca.qc import (
    NOT_RUN,
    QCCheck,
    QCStatus,
    QCVerdict,
    assess_quality,
    load_qc_registry,
    roll_up,
)
from tests.helpers import SegmentSpec, busy_profile, make_profile, uniform_profile


def chk(status: QCStatus) -> QCCheck:
    return QCCheck(
        id="x", title="x", status=status, value=None, threshold="t", sentence="s", source="src"
    )


def check(v: QCVerdict, check_id: str) -> QCCheck:
    return next(c for c in v.checks if c.id == check_id)


def profile(purity: float | None = None, ploidy: float | None = None) -> TumourProfile:
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(uniform_profile(1, 1).build, c), 2, 1, 1) for c in AUTOSOMES
    ]
    return make_profile(specs, purity=purity, ploidy=ploidy)


def with_hd(n: int) -> TumourProfile:
    """A 1+1 genome with one 0+0 segment of n bp on chromosome 2."""
    build = uniform_profile(1, 1).build
    specs: list[SegmentSpec] = []
    for c in AUTOSOMES:
        length = chromosome_length(build, c)
        if c == "2":
            specs.append((c, 1, 1000, 2, 1, 1))
            specs.append((c, 1001, 1000 + n, 0, 0, 0))
            specs.append((c, 1001 + n, length, 2, 1, 1))
        else:
            specs.append((c, 1, length, 2, 1, 1))
    return make_profile(specs)


def test_roll_up_worst_wins():
    assert roll_up([chk("passed"), chk("not_checked")]) == "passes"
    assert roll_up([chk("passed"), chk("warning")]) == "passes_with_warnings"
    assert roll_up([chk("warning"), chk("failed"), chk("not_checked")]) == "fails"


def test_registry_loads_with_draft_values():
    r = load_qc_registry()
    assert r.approval_commit is None
    assert r.checks["noisy_profile"].thresholds["hd_total_mb"] == 25
    assert {f.gene for f in r.fragile_sites["GRCh38"]} >= {"FHIT", "WWOX", "MACROD2"}


def test_low_purity_statuses():
    assert check(assess_quality(profile(purity=0.15), None), "low_purity").status == "warning"
    v = assess_quality(profile(purity=0.35), None)
    assert check(v, "low_purity").status == "passed" and v.deep_deletion_purity_note
    v = assess_quality(profile(purity=None), None)
    assert check(v, "low_purity").status == "not_checked"
    assert check(v, "low_purity").reason == "purity not supplied"
    assert not v.deep_deletion_purity_note


def test_near_normal_flags_flat_profile():
    assert check(assess_quality(uniform_profile(1, 1), None), "near_normal").status == "warning"
    assert check(assess_quality(busy_profile(), None), "near_normal").status == "passed"


def test_impossible_fit_rules():
    # modal autosomal major copy number 0
    assert check(assess_quality(uniform_profile(0, 0), None), "impossible_fit").status == "failed"
    # one 21 Mb homozygous deletion on an otherwise 1+1 genome
    assert check(assess_quality(with_hd(21_000_000), None), "impossible_fit").status == "failed"
    # supplied ploidy 3.0 vs segment ploidy ~2.0
    assert check(assess_quality(profile(ploidy=3.0), None), "impossible_fit").status == "failed"
    assert check(assess_quality(busy_profile(), None), "impossible_fit").status == "passed"


def test_verdict_lists_not_run_and_draft_flag():
    v = assess_quality(busy_profile(), None)
    assert v.not_run == list(NOT_RUN) and v.thresholds_approved is False


def test_impossible_fit_total_and_arm_rules():
    build = uniform_profile(1, 1).build
    # three 15 Mb deletions: each under the 20 Mb limit, 45 Mb in total
    specs: list[SegmentSpec] = []
    for c in AUTOSOMES:
        length = chromosome_length(build, c)
        if c in ("2", "3", "4"):
            specs += [(c, 1, 15_000_000, 0, 0, 0), (c, 15_000_001, length, 2, 1, 1)]
        else:
            specs.append((c, 1, length, 2, 1, 1))
    c_total = check(assess_quality(make_profile(specs), None), "impossible_fit")
    assert c_total.status == "failed" and "in total" in c_total.sentence
    # one 19 Mb deletion alone is under every limit
    assert check(assess_quality(with_hd(19_000_000), None), "impossible_fit").status == "passed"


def test_impossible_fit_arm_rule():
    build = uniform_profile(1, 1).build
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(build, c), 2, 1, 1) for c in AUTOSOMES if c != "21"
    ]
    # 21q spans 13.0-46.7 Mb; a 19 Mb deletion inside it is 56% of the arm, under the 20 Mb limit
    specs += [
        ("21", 1, 13_000_000, 2, 1, 1),
        ("21", 13_000_001, 32_000_000, 0, 0, 0),
        ("21", 32_000_001, 46_709_983, 2, 1, 1),
    ]
    c = check(assess_quality(make_profile(specs), None), "impossible_fit")
    assert c.status == "failed" and "Arm 21q" in c.sentence


def test_near_normal_allele_free_uses_total_cn():
    build = uniform_profile(1, 1).build
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(build, c), 2, None, None) for c in AUTOSOMES
    ]
    c = check(assess_quality(make_profile(specs), None), "near_normal")
    assert c.status == "warning" and "total copy number" in c.sentence
