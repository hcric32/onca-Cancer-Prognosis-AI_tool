from __future__ import annotations

import json
from pathlib import Path

from onca.annotation import arms
from onca.evidence.build import run_analysis_with_evidence
from onca.evolution import reading as reading_mod
from onca.evolution.paths import CancerTypePath, EvolutionPaths, TierEvent
from onca.evolution.reading import assess_evolution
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
                ci_low=0.3,
                ci_high=0.7,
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
