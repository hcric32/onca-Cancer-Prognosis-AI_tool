from __future__ import annotations

import json
from pathlib import Path

import pytest

from onca.annotation import arms
from onca.evidence.build import run_analysis_with_evidence
from onca.evolution import reading as reading_mod
from onca.evolution.paths import CancerTypePath, EvolutionPaths, TierEvent, wilson
from onca.evolution.reading import assess_evolution
from onca.evolution.registry import OutcomeStatement
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.models import TumourProfile
from onca.qc import QCVerdict
from onca.results import AnalysisResults
from onca.tools.registry import default_tools
from tests.helpers import make_profile, uniform_profile

OLD_RESULTS = Path(__file__).parents[1] / "data" / "results_pre_qc.json"


def _run(profile: TumourProfile, cancer_type: str | None = "LUAD"):
    results, _ = run_analysis_with_evidence(
        profile, default_tools(), cancer_type=cancer_type, sensitivity=False, bundle=False
    )
    return results


def reading(profile: TumourProfile, cancer_type: str | None = "LUAD", qc: QCVerdict | None = None):
    results = _run(profile, cancer_type)
    return assess_evolution(
        profile, results.tool_results, cancer_type, qc if qc is not None else results.qc
    )


def undoubled() -> TumourProfile:
    return uniform_profile(1, 1)


def doubled() -> TumourProfile:
    return uniform_profile(2, 2)


def total_cn_only() -> TumourProfile:
    specs = [(c, 1, chromosome_length(GenomeBuild.GRCH38, c), 4.0, None, None) for c in AUTOSOMES]
    return make_profile(specs)


def doubled_with_17p_loss() -> TumourProfile:
    a = next(x for x in arms(GenomeBuild.GRCH38) if x.name == "17p")
    specs = []
    for c in AUTOSOMES:
        end = chromosome_length(GenomeBuild.GRCH38, c)
        if c != a.chromosome:
            specs.append((c, 1, end, 4.0, 2, 2))
        else:
            specs.append((c, 1, a.end, 2.0, 2, 0))
            specs.append((c, a.end + 1, end, 4.0, 2, 2))
    return make_profile(specs)


def event(r, event_id):
    return next(e for e in r.events if e.event_id == event_id)


def test_undoubled_tumour_not_placed():
    r = reading(undoubled())
    assert r.status == "no_doubling" and r.events == []
    assert r.message == "Evolution path not available: no doubling detected."


def test_total_cn_only_input():
    r = reading(total_cn_only())
    assert r.status == "no_allele_data"
    assert r.message == (
        "Evolution path not available: needs allele-specific (major/minor) copy number."
    )


def test_doubled_without_cancer_type_keeps_labels():
    r = reading(doubled_with_17p_loss(), cancer_type=None)
    assert r.status == "labels_only" and r.events and not r.next_events
    assert r.message == "Cancer-type path not available: no cancer type given."


def test_type_without_path_keeps_labels():
    r = reading(doubled_with_17p_loss(), cancer_type="ZZZZ")
    assert r.status == "labels_only"
    assert r.message == (
        "Cancer-type path not available: too few doubled tumours in TCGA ZZZZ, "
        "or no TCGA cohort for this cancer type."
    )


def test_unvalidated_losses_shown_not_counted():
    e = event(reading(doubled_with_17p_loss()), "17p_loss")
    assert e.validated is False and e.counts is False


def test_qc_fail_marks_unreliable():
    results = _run(doubled())
    assert results.qc is not None
    failing = results.qc.model_copy(update={"verdict": "fails"})
    r = assess_evolution(doubled(), results.tool_results, "LUAD", failing)
    assert r.qc_unreliable is True
    assert reading(doubled()).qc_unreliable is False


def test_wgd_failed_is_not_run():
    results = _run(doubled())
    wgd = results.tool_results["wgd"].model_copy(update={"status": "failed", "data": {}})
    r = assess_evolution(doubled(), {**results.tool_results, "wgd": wgd}, "LUAD", None)
    assert r.status == "not_run"
    assert r.message == "Evolution path not available: the doubling call did not run."


def test_placed_with_path(monkeypatch):
    path = CancerTypePath(
        cancer_type="LUAD",
        n_doubled=50,
        n_total=100,
        events=[
            TierEvent(
                event_id="8q_gain",
                kind="gain",
                tier="after",
                fraction_in_tier=0.5,
                ci_low=wilson(10, 20)[0],
                ci_high=wilson(10, 20)[1],
                prevalence=0.4,
                n_with_event=20,
            )
        ],
    )
    base = reading_mod.load_evolution_paths()
    patched = EvolutionPaths(
        version=base.version,
        approval_commit=base.approval_commit,
        built_from=base.built_from,
        onca_version=base.onca_version,
        paths={"LUAD": path},
    )
    monkeypatch.setattr(reading_mod, "load_evolution_paths", lambda: patched)
    r = reading(doubled_with_17p_loss())
    assert r.status == "placed"
    assert [n.event_id for n in r.next_events] == ["8q_gain"]
    assert r.next_events_exploratory is True


def test_old_results_without_evolution_load():
    data = json.loads(OLD_RESULTS.read_text(encoding="utf-8"))
    assert "evolution" not in data
    assert AnalysisResults.model_validate(data).evolution is None


def test_analysis_carries_reading():
    results, _ = run_analysis_with_evidence(
        doubled(), default_tools(), cancer_type="luad", sensitivity=False
    )
    assert results.evolution is not None
    assert results.evolution.cancer_type == "LUAD"
    direct = assess_evolution(doubled(), results.tool_results, "LUAD", results.qc)
    assert results.evolution == direct


# --- binding constraints ---------------------------------------------------------------------


def test_total_cn_only_two_copies_is_no_allele_data_not_no_doubling():
    specs = [(c, 1, chromosome_length(GenomeBuild.GRCH38, c), 2.0, None, None) for c in AUTOSOMES]
    r = reading(make_profile(specs))
    assert r.status == "no_allele_data"
    assert r.message == (
        "Evolution path not available: needs allele-specific (major/minor) copy number."
    )


def _arm_profile(states: dict[str, tuple[int, int]]) -> TumourProfile:
    """Doubled (2,2) genome with the named arms set to (major, minor)."""
    by_arm = {a.name: a for a in arms(GenomeBuild.GRCH38)}
    specs = []
    for c in AUTOSOMES:
        end = chromosome_length(GenomeBuild.GRCH38, c)
        special = sorted(
            (by_arm[n] for n in states if by_arm[n].chromosome == c), key=lambda a: a.start
        )
        pos = 1
        for a in special:
            if a.start > pos:
                specs.append((c, pos, a.start - 1, 4.0, 2, 2))
            ma, mi = states[a.name]
            specs.append((c, a.start, a.end, float(ma + mi), ma, mi))
            pos = a.end + 1
        if pos <= end:
            specs.append((c, pos, end, 4.0, 2, 2))
    return make_profile(specs)


def _assess(
    profile: TumourProfile,
    calls: dict[str, str],
    monkeypatch,
    validated=(),
    cancer_type="LUAD",
    amplified=None,
    registry_update=None,
    paths_update=None,
):
    results = _run(profile, cancer_type)
    tr = dict(results.tool_results)
    an = tr["aneuploidy"]
    tr["aneuploidy"] = an.model_copy(update={"data": {**an.data, "calls": calls}})
    if amplified is not None:
        g = tr["gene_cn"]
        tr["gene_cn"] = g.model_copy(update={"data": {**g.data, "amplified": amplified}})
    monkeypatch.setattr(reading_mod, "feature_validated", lambda key: key in validated)
    if registry_update:
        reg = reading_mod.load_evolution_registry().model_copy(update=registry_update)
        monkeypatch.setattr(reading_mod, "load_evolution_registry", lambda: reg)
    if paths_update:
        pth = reading_mod.load_evolution_paths().model_copy(update=paths_update)
        monkeypatch.setattr(reading_mod, "load_evolution_paths", lambda: pth)
    return assess_evolution(profile, tr, cancer_type, None)


def test_validated_gain_counts(monkeypatch):
    r = _assess(
        _arm_profile({"8q": (4, 2)}),
        {"8q": "gain"},
        monkeypatch,
        validated={"evolution.timing.gain"},
    )
    e = event(r, "8q_gain")
    assert e.label == "before" and e.validated is True and e.counts is True


def test_validated_but_ambiguous_does_not_count(monkeypatch):
    r = _assess(
        _arm_profile({"8q": (4, 3)}),
        {"8q": "gain"},
        monkeypatch,
        validated={"evolution.timing.gain"},
    )
    e = event(r, "8q_gain")
    assert e.label == "ambiguous" and e.validated is True and e.counts is False


def test_loh_validation_copy_neutral_vs_from_loss(monkeypatch):
    keys = {"evolution.arm_loh", "evolution.timing.cnloh", "evolution.timing.loss"}
    r = _assess(
        _arm_profile({"1p": (4, 0), "17p": (2, 0)}),
        {"1p": "neutral", "17p": "loss"},
        monkeypatch,
        validated=keys,
    )
    assert event(r, "1p_loh").validated is True and event(r, "1p_loh").counts is True
    assert event(r, "17p_loh").validated is False and event(r, "17p_loh").counts is False
    assert event(r, "17p_loss").validated is True


def test_amplification_events_only_for_driver_genes(monkeypatch):
    for ok in (True, False):
        r = _assess(
            doubled(),
            {},
            monkeypatch,
            validated={"gene_cn.amplification"} if ok else (),
            amplified=["EGFR", "MYC"],
            registry_update={"driver_amplifications": {"LUAD": ["EGFR", "KRAS"]}},
        )
        amps = [e for e in r.events if e.kind == "amplification"]
        assert [e.event_id for e in amps] == ["EGFR_amp"]
        assert amps[0].label == "present"
        assert amps[0].validated is ok and amps[0].counts is ok


@pytest.mark.parametrize(
    "reg_commit,path_commit,draft",
    [(None, "abc", True), ("abc", None, True), (None, None, True), ("abc", "def", False)],
)
def test_draft_flag(monkeypatch, reg_commit, path_commit, draft):
    r = _assess(
        undoubled(),
        {},
        monkeypatch,
        registry_update={"approval_commit": reg_commit},
        paths_update={"approval_commit": path_commit},
    )
    assert r.draft is draft


def _statement(sid, event_id, cancer_types, verified=True):
    return OutcomeStatement(
        id=sid,
        event_id=event_id,
        cancer_types=cancer_types,
        text=f"text {sid}",
        effect="e",
        cohort="c",
        doi="d",
        location="l",
        verified=verified,
    )


def test_context_filters_statements(monkeypatch):
    statements = [
        _statement("wgd_luad", "wgd", ["LUAD"]),
        _statement("wgd_any", "wgd", ["*"]),
        _statement("wgd_brca", "wgd", ["BRCA"]),
        _statement("wgd_unverified", "wgd", ["LUAD"], verified=False),
        _statement("present", "17p_loss", ["LUAD"]),
        _statement("absent", "8q_gain", ["LUAD"]),
    ]
    r = _assess(
        _arm_profile({"17p": (2, 0)}),
        {"17p": "loss"},
        monkeypatch,
        registry_update={"outcome_statements": statements},
    )
    assert r.context == ["text wgd_luad", "text wgd_any", "text present"]


def test_next_events_exploratory_flips_when_validated(monkeypatch):
    on = _assess(undoubled(), {}, monkeypatch)
    assert on.next_events_exploratory is True
    off = _assess(undoubled(), {}, monkeypatch, validated={"evolution.next_events"})
    assert off.next_events_exploratory is False


def test_labels_use_the_unrounded_ploidy(monkeypatch: pytest.MonkeyPatch) -> None:
    # ING-05: the labels change above ploidy 5.5. Every segment has 5.50003 copies, which the
    # results show as 5.5; the label rule must get the value above the limit.
    seen: list[float] = []
    real = reading_mod.arm_events

    def spy(states, ploidy, **kw):
        seen.append(ploidy)
        return real(states, ploidy, **kw)

    monkeypatch.setattr(reading_mod, "arm_events", spy)
    reading(uniform_profile(2.75002, 2.75001))
    assert seen and all(p == pytest.approx(5.50003, abs=1e-9) for p in seen)
