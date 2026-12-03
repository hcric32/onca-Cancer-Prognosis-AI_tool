import pytest

from onca.evolution.paths import TierEvent, load_evolution_paths, timed_votes, wilson


def test_every_packaged_event_has_a_unique_timed_n():
    paths = load_evolution_paths()
    events = [e for p in paths.paths.values() for e in p.events]
    assert len(events) == 2620
    for e in events:
        n = timed_votes(e)
        k = round(e.fraction_in_tier * n)
        assert 1 <= n <= e.n_with_event and wilson(k, n) == (e.ci_low, e.ci_high)


def test_stad_20q_gain_timed_n():
    e = next(x for x in load_evolution_paths().paths["STAD"].events if x.event_id == "20q_gain")
    assert timed_votes(e) == 77  # 62 of 77 after doubling (0.8051948...)


def test_unrecoverable_event_is_refused():
    bad = TierEvent(
        event_id="1p_gain",
        kind="gain",
        tier="after",
        fraction_in_tier=0.7,
        ci_low=0.1,
        ci_high=0.2,
        prevalence=0.5,
        n_with_event=10,
    )
    with pytest.raises(ValueError, match="no unique timed n"):
        timed_votes(bad)
