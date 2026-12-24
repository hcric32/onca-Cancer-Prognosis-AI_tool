from __future__ import annotations

from typing import Any

import pandas as pd
import pytest

from onca.qc import QCVerdict
from onca.subclonal import evidence as ev
from onca.subclonal.evidence import SubclonalEvidence, compute_subclonal, read_fit
from onca.tools.base import INPUT_OUTSIDE_VALIDATION
from tests.helpers import make_profile, patch_validated
from tests.subclonal.helpers import fit_table, mutations, profile


class Fake:
    def __init__(self, result: pd.DataFrame) -> None:
        self.result, self.calls = result, []

    def __call__(self, table: pd.DataFrame, *a: Any, **k: Any) -> pd.DataFrame:
        self.calls.append(table)
        return self.result


def _run(result: pd.DataFrame, n: int = 120, **kw: Any) -> ev.SubclonalEvidence:
    kw.setdefault("assay", "wgs")
    return compute_subclonal(profile(), mutations(n), 2.0, None, run=Fake(result), **kw)


def _qc(verdict: str) -> QCVerdict:
    return QCVerdict(
        verdict=verdict,  # type: ignore[arg-type]
        checks=[],
        not_run=[],
        thresholds_approved=True,
        registry_version="t",
        purity=0.5,
        deep_deletion_purity_note=False,
    )


def test_yes_when_subclonal_cluster_counts() -> None:
    out = _run(fit_table((700, 1.0), (300, 0.5)))
    assert out.answer == "yes"
    assert out.clonal_fraction == pytest.approx(0.70)
    assert out.uncertainty == 0.15
    assert out.reasons == []
    assert len(out.snv_ccfs) == 1000 and set(out.snv_ccfs) == {1.0, 0.5}


def test_no_when_only_clonal() -> None:
    out = _run(fit_table((500, 1.0), (500, 0.95)))
    assert out.answer == "no"
    assert out.clonal_fraction == 1.0


def test_small_cluster_below_share_ignored() -> None:
    out = _run(fit_table((970, 1.0), (30, 0.4)))
    assert out.answer == "no"
    assert out.clonal_fraction == pytest.approx(0.97)


def test_cluster_of_one_snv_never_counts() -> None:
    answer, cf, _ = read_fit(fit_table((19, 1.0), (1, 0.4)), 0.01)
    assert answer == "no" and cf == pytest.approx(0.95)


def test_cluster_at_exactly_the_clonal_cutoff_is_clonal() -> None:
    assert read_fit(fit_table((4, 0.9)), 0.05) == ("no", 1.0, None)


def test_cluster_holding_exactly_the_share_counts() -> None:
    # 5 of 100 SNVs is exactly 5%; 4 of 100 is below it.
    assert read_fit(fit_table((95, 1.0), (5, 0.5)), 0.05) == ("yes", 0.95, None)
    assert read_fit(fit_table((96, 1.0), (4, 0.5)), 0.05) == ("no", 0.96, None)


def test_collapse_guard() -> None:
    out = _run(fit_table((1000, 0.8)))
    assert out.answer == "not_enough_data"
    assert out.reasons == ["The fit could not separate a clonal group."]
    assert out.clonal_fraction is None and out.uncertainty is None


def test_read_fit_returns_reason_on_collapse() -> None:
    assert read_fit(fit_table((50, 0.7), (50, 0.5)), 0.05) == (
        "not_enough_data",
        None,
        "The fit could not separate a clonal group.",
    )


def _refused(out: ev.SubclonalEvidence, fake: Fake, reason: str) -> None:
    assert out.answer == "not_enough_data"
    assert out.reasons == [reason]
    assert fake.calls == []


def test_gate_reasons() -> None:
    fake = Fake(fit_table((100, 1.0)))
    # QC fails
    out = compute_subclonal(profile(), mutations(150), 2.0, _qc("fails"), "wgs", run=fake)
    _refused(out, fake, "Input quality fails, so this cannot be judged.")
    # no purity
    out = compute_subclonal(profile(purity=None), mutations(150), 2.0, None, "wgs", run=fake)
    _refused(
        out,
        fake,
        "No tumour purity was given or found, so allele fractions cannot be converted.",
    )
    assert out.purity_source == "none" and out.purity_used is None
    # too few SNVs
    out = compute_subclonal(profile(), mutations(99), 2.0, None, "wgs", run=fake)
    _refused(out, fake, "Too few SNVs to judge (99; needs 100 or more).")
    assert out.n_snvs == 99
    # low depth: depth 20, purity 0.5, ploidy 2 -> nrpcc 5 (shipped cut-off: 10)
    out = compute_subclonal(profile(), mutations(150, depth=20, alt=5), 2.0, None, "wgs", run=fake)
    _refused(out, fake, "Read depth is too low to judge (nrpcc 5; needs 10 or more).")
    assert out.nrpcc == pytest.approx(5.0)


def test_qc_passes_with_warnings_still_runs() -> None:
    fake = Fake(fit_table((700, 1.0), (300, 0.5)))
    out = compute_subclonal(
        profile(), mutations(150), 2.0, _qc("passes_with_warnings"), "wgs", run=fake
    )
    assert out.answer == "yes" and len(fake.calls) == 1


def test_assay_rule_b(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_validated(monkeypatch, "subclonal.presence")
    wgs = _run(fit_table((700, 1.0), (300, 0.5)), assay="wgs")
    assert wgs.validated and INPUT_OUTSIDE_VALIDATION not in wgs.qc_flags
    for assay in ("exome", "panel", "not_stated"):
        out = _run(fit_table((700, 1.0), (300, 0.5)), assay=assay)
        assert INPUT_OUTSIDE_VALIDATION in out.qc_flags
        assert out.validated is False
        assert out.assay == assay


def test_shipped_flags_after_s2() -> None:
    # Check S2 validated presence only (WGS); the clonal fraction stays not validated.
    out = _run(fit_table((700, 1.0), (300, 0.5)))
    assert out.validated is True and out.clonal_fraction_validated is False


def test_cap_10000_seeded() -> None:
    fake1, fake2 = Fake(fit_table((100, 1.0))), Fake(fit_table((100, 1.0)))
    ms = mutations(12_000)
    compute_subclonal(profile(), ms, 2.0, None, "wgs", run=fake1)
    compute_subclonal(profile(), ms, 2.0, None, "wgs", run=fake2)
    a, b = fake1.calls[0], fake2.calls[0]
    assert len(a) == 10_000
    assert a["mutation_id"].tolist() == b["mutation_id"].tolist()
    out = compute_subclonal(profile(), ms, 2.0, None, "wgs", run=Fake(fit_table((100, 1.0))))
    assert out.n_snvs == 12_000 and "snvs_capped_at_10000" in out.qc_flags


def test_purity_one_and_source_recorded() -> None:
    fake = Fake(fit_table((700, 1.0), (300, 0.5)))
    out = compute_subclonal(
        profile(purity=1.0), mutations(150), 2.0, None, "wgs", run=fake, user_purity=True
    )
    assert out.answer == "yes"
    assert out.purity_used == 1.0 and out.purity_source == "user"
    assert fake.calls[0]["tumour_content"].eq(1.0).all()
    assert out.nrpcc == pytest.approx(50.0)  # 100 * 1 / (1 * 2 + 0)
    caller = compute_subclonal(profile(purity=0.6), mutations(150), 2.0, None, "wgs", run=fake)
    assert caller.purity_source == "caller" and caller.purity_used == 0.6


def test_ploidy_from_tool_when_profile_has_none() -> None:
    out = compute_subclonal(
        profile(ploidy=None), mutations(150), 4.0, None, "wgs", run=Fake(fit_table((100, 1.0)))
    )
    assert out.nrpcc == pytest.approx(100 * 0.5 / (0.5 * 4 + 1))


def test_cutoffs_file_and_copy() -> None:
    cut = ev.load_cutoffs()
    assert cut == {
        "status": "S2",
        "min_snvs": 100,
        "min_nrpcc": 10,
        "cluster_share": 0.05,
        "clonal_fraction_uncertainty": 0.15,
        "source": "check S2 (presence only) passed 2026-12-09; cut-offs tuned on the tuning set "
        "(docs/validation/subclonal-checks.md); clonal-fraction uncertainty still provisional; "
        "min_nrpcc was raised from S2's tuned 6 to 10 by Harry on 2026-12-10 as a "
        "deliberate, more cautious choice (S2 supported 6; evidence for nrpcc 6-10 is "
        "simulated read thinning only)",
    }
    assert _run(fit_table((700, 1.0), (300, 0.5))).cutoffs == cut


def test_clonal_fraction_has_its_own_flag(monkeypatch: pytest.MonkeyPatch) -> None:
    # Presence validated (S2) while the clonal fraction is not: the two flags differ.
    patch_validated(monkeypatch, "subclonal.presence")
    wgs = _run(fit_table((700, 1.0), (300, 0.5)), assay="wgs")
    assert wgs.validated is True and wgs.clonal_fraction_validated is False
    patch_validated(monkeypatch, "subclonal.presence", "subclonal.clonal_fraction")
    both = _run(fit_table((700, 1.0), (300, 0.5)), assay="wgs")
    assert both.validated and both.clonal_fraction_validated
    exome = _run(fit_table((700, 1.0), (300, 0.5)), assay="exome")
    assert not exome.validated and not exome.clonal_fraction_validated


def test_old_evidence_without_the_flag_loads() -> None:
    out = _run(fit_table((700, 1.0), (300, 0.5)))
    data = out.model_dump()
    del data["clonal_fraction_validated"]
    assert SubclonalEvidence.model_validate(data).clonal_fraction_validated is False


def test_total_only_copy_number_is_refused_not_read_as_loh() -> None:
    # EVO-1: without major/minor copy number a clonal tumour could be answered "yes".
    fake = Fake(fit_table((700, 1.0), (300, 0.5)))
    prof = make_profile([("1", 1, 200_000_000, 2.0, None, None)], purity=0.5, ploidy=2.0)
    out = compute_subclonal(prof, mutations(150), 2.0, None, "wgs", run=fake)
    _refused(out, fake, ev.REASON_NO_ALLELES)
    assert ev.REASON_NO_ALLELES == (
        "Major and minor copy number are missing for too much of the genome, so allele "
        "fractions cannot be converted."
    )
    assert out.n_snvs == 0
    assert out.notes == ["Dropped 150 SNVs: their segment has no major and minor copy number."]


def test_mostly_total_only_copy_number_is_refused() -> None:
    # Alleles known over 60% of the covered genome (Onca's allele-specific tools need 80%),
    # with enough SNVs left in that part to have been fitted.
    fake = Fake(fit_table((700, 1.0), (300, 0.5)))
    prof = make_profile(
        [("1", 1, 60_000, 2.0, 1.0, 1.0), ("1", 60_001, 100_000, 2.0, None, None)],
        purity=0.5,
        ploidy=2.0,
    )
    out = compute_subclonal(prof, mutations(150), 2.0, None, "wgs", run=fake)
    _refused(out, fake, ev.REASON_NO_ALLELES)


def test_small_share_without_alleles_still_answers_and_is_counted() -> None:
    fake = Fake(fit_table((100, 1.0)))
    prof = make_profile(
        [("1", 1, 90_000, 2.0, 1.0, 1.0), ("1", 90_001, 100_000, 2.0, None, None)],
        purity=0.5,
        ploidy=2.0,
    )
    both = mutations(150)
    both = both.model_copy(update={"snvs": both.snvs + mutations(20, start=95_000).snvs})
    out = compute_subclonal(prof, both, 2.0, None, "wgs", run=fake)
    assert out.answer == "no" and out.n_snvs == 150 and len(fake.calls[0]) == 150
    assert out.notes == ["Dropped 20 SNVs: their segment has no major and minor copy number."]
