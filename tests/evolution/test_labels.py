from __future__ import annotations

import pytest

from onca.annotation import arms
from onca.evolution.labels import arm_events, arm_states, label_gain, label_loh, label_loss
from onca.evolution.model import ArmState, PathEvent
from onca.genome import GenomeBuild
from tests.helpers import make_profile


def _arm(name: str):
    return next(a for a in arms(GenomeBuild.GRCH38) if a.name == name)


def _seg(a, frac0, frac1, major, minor):
    n = a.end - a.start + 1
    s = a.start + int(n * frac0)
    e = a.start + int(n * frac1) - 1
    if major is None:
        return (a.chromosome, s, e, 4.0, None, None)
    return (a.chromosome, s, e, major + minor, major, minor)


def _states(specs, calls):
    return arm_states(make_profile(specs), calls, 0.8, 0.8, 0.2)


def _events(specs, calls, ploidy=3.0):
    return {e.event_id: e for e in arm_events(_states(specs, calls), ploidy)}


def _state(arm, major, minor, call, loh="no_loh"):
    return ArmState(
        arm=arm,
        major=major,
        minor=minor,
        dominant_fraction=1.0,
        arm_call=call,
        loh_call=loh,
        copy_neutral_loh=False,
    )


@pytest.mark.parametrize(
    "state,label", [((4, 2), "before"), ((3, 2), "after"), ((4, 3), "ambiguous")]
)
def test_gain_labels(state, label):
    assert label_gain(_state("8q", *state, "gain"))[0] == label


@pytest.mark.parametrize(
    "state,label", [((2, 1), "after"), ((1, 1), "after"), ((2, 0), "before"), ((1, 0), "after")]
)
def test_loss_labels(state, label):
    assert label_loss(_state("17p", *state, "loss"))[0] == label


@pytest.mark.parametrize(
    "state,label", [((2, 0), "before"), ((4, 0), "before"), ((3, 0), "ambiguous")]
)
def test_loh_labels(state, label):
    assert label_loh(_state("9p", *state, "neutral", "loh"))[0] == label


def test_mixed_arm_is_ambiguous():
    a = _arm("5p")
    specs = [_seg(a, 0, 0.6, 4, 2), _seg(a, 0.6, 1, 3, 2)]
    st = {s.arm: s for s in _states(specs, {"5p": "gain"})}
    assert st["5p"].major is None
    ev = _events(specs, {"5p": "gain"})["5p_gain"]
    assert ev.label == "ambiguous"
    assert ev.reason == "the arm has mixed or missing allele states"


def test_part_missing_alleles_is_ambiguous():
    a = _arm("5p")
    specs = [_seg(a, 0, 0.9, 4, 2), _seg(a, 0.9, 1, None, None)]
    assert _events(specs, {"5p": "gain"})["5p_gain"].label == "ambiguous"


def test_not_called_arm_gives_no_event():
    a = _arm("5p")
    specs = [_seg(a, 0, 1, 4, 2)]
    assert "5p_gain" not in _events(specs, {"5p": "not_called"})
    assert "5p_gain" not in _events(specs, {"5p": "neutral"})


def test_high_ploidy_all_ambiguous():
    specs = [_seg(_arm("5p"), 0, 1, 4, 2), _seg(_arm("17p"), 0, 1, 2, 0)]
    states = _states(specs, {"5p": "gain", "17p": "loss"})
    events = arm_events(states, ploidy=6.2)
    assert {e.event_id for e in events} >= {"5p_gain", "17p_loss", "17p_loh"}
    assert {e.reason for e in events} == {"possible second doubling"}
    assert all(isinstance(e, PathEvent) and not e.validated and not e.counts for e in events)


def test_copy_neutral_loh_flag():
    a = _arm("9p")
    specs = [_seg(a, 0, 1, 4, 0)]
    s9 = {s.arm: s for s in _states(specs, {"9p": "neutral"})}["9p"]
    assert s9.loh_call == "loh" and s9.copy_neutral_loh
    ev = _events(specs, {"9p": "neutral"})
    assert ev["9p_loh"].label == "before" and "9p_gain" not in ev


def test_low_coverage_loh_not_called():
    st = {s.arm: s for s in _states([_seg(_arm("9p"), 0, 0.3, 2, 0)], {})}
    assert st["9p"].loh_call == "not_called"
