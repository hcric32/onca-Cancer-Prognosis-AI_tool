from __future__ import annotations

import json
import re
from importlib.resources import files

from onca import validation_status as vs
from onca.evolution.model import EventKind, PathEvent
from onca.evolution.paths import CancerTypePath, TierEvent, load_evolution_paths, place
from onca.evolution.registry import load_evolution_registry


def _tier(eid: str, kind: EventKind, tier: str, prev: float) -> TierEvent:
    return TierEvent.model_validate(
        {
            "event_id": eid,
            "kind": kind,
            "tier": tier,
            "fraction_in_tier": 0.5,
            "ci_low": 0.51,
            "ci_high": 0.6,
            "prevalence": prev,
            "n_with_event": 10,
        }
    )


def _ev(eid: str, kind: EventKind, counts: bool) -> PathEvent:
    return PathEvent(
        event_id=eid, kind=kind, label="present", reason=None, validated=False, counts=counts
    )


def test_registry_loads_approved_values() -> None:
    reg = load_evolution_registry()
    raw = json.loads(files("onca").joinpath("data", "evolution_checks.json").read_text())
    assert (reg.arm_state_dominant_fraction, reg.loh_altered, reg.loh_neutral) == (0.8, 0.8, 0.2)
    assert reg.high_ploidy == 5.5
    assert isinstance(reg.min_doubled_per_cancer_type, int)
    assert reg.min_doubled_per_cancer_type > 0
    assert reg.min_doubled_per_cancer_type == raw["min_doubled_per_cancer_type"]
    assert sorted({c.group for c in reg.checks}) == ["0", "1", "2", "3", "3a"]


def test_registry_and_paths_approved() -> None:
    reg = load_evolution_registry()
    paths = load_evolution_paths()
    for commit in (reg.approval_commit, paths.approval_commit):
        assert commit is not None
        assert re.fullmatch(r"[0-9a-f]{7,40}", commit)
    assert paths.paths  # the approved registry's paths are built, not empty
    assert paths.version != "0"
    assert all(p.n_doubled >= reg.min_doubled_per_cancer_type for p in paths.paths.values())
    assert reg.approval_commit == "7bd4ee3"  # the frozen registry approval
    assert paths.approval_commit == reg.approval_commit


def test_fresh_reading_is_not_a_draft() -> None:
    from onca.evidence.build import run_analysis_with_evidence
    from onca.tools.registry import default_tools
    from tests.evolution.test_reading import doubled_with_17p_loss

    results, _ = run_analysis_with_evidence(
        doubled_with_17p_loss(),
        default_tools(),
        cancer_type="LUAD",
        sensitivity=False,
        bundle=False,
    )
    assert results.evolution is not None
    assert results.evolution.draft is False


def test_place_matches_counted_events_only_and_suggests_missing() -> None:
    events = [_tier("a", "gain", "before", 0.9), _tier("b", "loh", "before", 0.5)]
    events += [_tier(f"n{i}", "gain", "after", 0.1 * i) for i in range(1, 8)]
    events += [
        _tier("held", "gain", "after", 0.95),
        _tier("lost", "loss", "after", 0.99),
        _tier("amp", "amplification", "after", 0.45),
    ]
    path = CancerTypePath(cancer_type="X", n_doubled=40, n_total=100, events=events)
    tumour = [
        _ev("a", "gain", True),
        _ev("b", "loh", False),  # not counted: not matched
        _ev("n7", "gain", True),
        _ev("held", "gain", False),  # held back but present: never suggested
    ]
    before, after, nxt = place(tumour, path)
    assert before == ["a"]
    assert after == ["n7"]
    assert [n.event_id for n in nxt] == ["n6", "n5", "amp", "n4", "n3"]
    assert [n.fraction for n in nxt] == [0.1 * 6, 0.1 * 5, 0.45, 0.1 * 4, 0.1 * 3]
    assert all(n.n == 40 for n in nxt)


def test_timing_loss_key_not_validated() -> None:
    assert vs.feature_validated("evolution.timing.loss") is False
    assert "no duplicated allele" in vs.load_validation_status()["evolution.timing.loss"].evidence


def test_only_events_clearly_after_doubling_are_listed() -> None:
    bare = _tier("bare", "gain", "after", 0.9).model_copy(update={"ci_low": 0.5})
    clear = _tier("clear", "gain", "after", 0.3).model_copy(update={"ci_low": 0.51})
    path = CancerTypePath(cancer_type="X", n_doubled=40, n_total=100, events=[bare, clear])
    assert [n.event_id for n in place([], path)[2]] == ["clear"]
