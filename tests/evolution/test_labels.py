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


@pytest.mark.parametrize("loh_end,call", [(97_360_000, "loh"), (97_359_999, "not_called")])
def test_arm_loh_starts_at_exactly_80_percent_of_the_covered_arm(loh_end, call):
    # 1p is 121,700,000 bases long; 80% of it is 97,360,000.
    specs = [
        ("1", 1, loh_end, 2.0, 2.0, 0.0),
        ("1", loh_end + 1, 121_700_000, 2.0, 1.0, 1.0),
    ]
    st = {s.arm: s for s in _states(specs, {"1p": "neutral"})}
    assert st["1p"].loh_call == call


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


# ---- doubled-genome rule (owner decision 2026-11-28): gains and losses are timed against the
# doubled genome (2:2), not against round(ploidy) -----------------------------------------------

DOUBLED_GAIN = "gain relative to ploidy only; no allele is above the doubled genome's 2 copies"
DOUBLED_LOSS = "loss relative to ploidy only; the arm keeps at least the doubled genome's 4 copies"
UNTESTED = "outside the allele states the timing check tested (major copy number 3-4)"


@pytest.mark.parametrize(
    "state,label,reason",
    [
        ((2, 2), "ambiguous", DOUBLED_GAIN),  # the doubled genome itself (1:1 -> 2:2)
        ((2, 1), "ambiguous", DOUBLED_GAIN),
        ((4, 2), "before", None),
        ((4, 4), "before", None),
        ((3, 1), "after", None),
        ((3, 2), "after", None),
        ((3, 0), "after", None),
        ((4, 1), "ambiguous", "more than one route explains this state"),
        ((5, 1), "after", UNTESTED),
        ((5, 0), "after", UNTESTED),
        ((5, 3), "after", UNTESTED),
        ((6, 2), "before", UNTESTED),
    ],
)
def test_gain_state_table(state, label, reason):
    assert label_gain(_state("8q", *state, "gain")) == (label, reason)


@pytest.mark.parametrize(
    "state,label,reason",
    [
        ((4, 0), "ambiguous", DOUBLED_LOSS),
        ((2, 2), "ambiguous", DOUBLED_LOSS),  # 2:2 on a high (e.g. 5) baseline
        ((3, 1), "ambiguous", DOUBLED_LOSS),
        ((2, 1), "after", None),
        ((2, 0), "before", None),
        ((1, 1), "after", None),
        ((3, 0), "after", None),
    ],
)
def test_loss_state_table(state, label, reason):
    assert label_loss(_state("17p", *state, "loss")) == (label, reason)


@pytest.mark.parametrize("loh_call", ["loh", "no_loh", "not_called"])
@pytest.mark.parametrize("state", [(4, 0), (6, 0)])
def test_gain_called_even_major_no_minor_is_cnloh_before(state, loh_call):
    events = arm_events([_state("9p", *state, "gain", loh_call)], ploidy=3.0)
    assert [(e.event_id, e.kind, e.label, e.reason) for e in events] == [
        ("9p_loh", "loh", "before", None)
    ]


def test_doubled_genome_gain_and_loss_events_never_count():
    states = [_state("1q", 2, 2, "gain"), _state("13q", 2, 2, "loss")]
    events = {e.event_id: e for e in arm_events(states, ploidy=3.0)}
    assert events["1q_gain"].label == "ambiguous" and events["1q_gain"].reason == DOUBLED_GAIN
    assert events["13q_loss"].label == "ambiguous" and events["13q_loss"].reason == DOUBLED_LOSS
    assert not any(e.counts for e in events.values())


def test_doubled_genome_profile_called_gain_on_baseline_three():
    a = _arm("5p")
    ev = _events([_seg(a, 0, 1, 2, 2)], {"5p": "gain"}, ploidy=3.0)
    assert ev["5p_gain"].label == "ambiguous" and ev["5p_gain"].reason == DOUBLED_GAIN
