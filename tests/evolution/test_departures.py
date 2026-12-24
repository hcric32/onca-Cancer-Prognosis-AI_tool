from __future__ import annotations

import pytest

from onca.evolution import departures as dep_mod
from onca.evolution.departures import compute_departures
from onca.evolution.model import PathEvent
from onca.evolution.paths import CancerTypePath, TierEvent, load_evolution_paths, wilson
from onca.evolution.reading import EvolutionReading
from tests.evolution.helpers import patch_luad_path
from tests.evolution.test_display import placed
from tests.evolution.test_reading import doubled, doubled_with_17p_loss, reading


def tier(event_id: str, kind: str, which: str, k: int, n: int, n_with_event: int) -> TierEvent:
    lo, hi = wilson(k, n)
    return TierEvent(
        event_id=event_id,
        kind=kind,
        tier=which,
        fraction_in_tier=k / n,
        ci_low=lo,
        ci_high=hi,
        prevalence=n_with_event / 100,
        n_with_event=n_with_event,
    )


def make_path(*events: TierEvent) -> CancerTypePath:
    return CancerTypePath(cancer_type="LUAD", n_doubled=100, n_total=200, events=list(events))


def ev(event_id: str, kind: str, label: str) -> PathEvent:
    return PathEvent(
        event_id=event_id, kind=kind, label=label, reason=None, validated=True, counts=True
    )


def test_timing_unlike_needs_a_confident_opposite_tier():
    path = make_path(tier("8q_gain", "gain", "after", 41, 50, 60))
    d = compute_departures([ev("8q_gain", "gain", "before")], path, "v")
    assert [x.event_id for x in d.timing_unlike] == ["8q_gain"]
    assert d.timing_unlike[0].n_timed == 50 and d.timing_unlike[0].type_tier == "after"
    assert d.timing_unlike[0].label == "before"


def test_timing_unlike_ordered_by_fraction_highest_first():
    path = make_path(
        tier("8q_gain", "gain", "after", 41, 50, 60),
        tier("1q_gain", "gain", "after", 48, 50, 60),
        tier("17p_loss", "loss", "before", 45, 50, 60),
    )
    d = compute_departures(
        [ev("8q_gain", "gain", "before"), ev("1q_gain", "gain", "before"),
         ev("17p_loss", "loss", "after")],
        path,
        "v",
    )  # fmt: skip
    assert [x.event_id for x in d.timing_unlike] == ["1q_gain", "17p_loss", "8q_gain"]


def test_coin_flip_tier_is_never_a_departure():
    path = make_path(tier("8q_gain", "gain", "after", 11, 20, 25))
    assert wilson(11, 20)[0] <= 0.5
    d = compute_departures([ev("8q_gain", "gain", "before")], path, "v")
    assert d.timing_unlike == [] and d.matches == [] and d.path_events == []


def test_ci_low_exactly_half_is_not_confident(monkeypatch):
    t = TierEvent(
        event_id="8q_gain",
        kind="gain",
        tier="after",
        fraction_in_tier=0.8,
        ci_low=0.5,
        ci_high=0.95,
        prevalence=0.5,
        n_with_event=20,
    )
    monkeypatch.setattr(dep_mod, "timed_votes", lambda e: 20)
    d = compute_departures([ev("8q_gain", "gain", "before")], make_path(t), "v")
    assert d.timing_unlike == [] and d.matches == [] and d.path_events == []


def test_loh_and_amplification_never_timed():
    path = make_path(tier("17p_loh", "loh", "before", 30, 30, 30))
    d = compute_departures(
        [ev("17p_loh", "loh", "after"), ev("MYC_amp", "amplification", "present")], path, "v"
    )
    assert d.timing_unlike == [] and d.matches == [] and d.path_events == []
    # MYC_amp is absent from the path (amplifications never are in it): not uncommon
    assert d.uncommon == []


def test_event_absent_from_the_path_is_not_uncommon():
    # The paths builder drops tied and all-ambiguous events, so absent is not "never seen".
    path = make_path(tier("3q_gain", "gain", "after", 5, 6, 9))
    d = compute_departures(
        [ev("3q_gain", "gain", "after"), ev("10p_gain", "gain", "before"),
         ev("18q_loss", "loss", "ambiguous"), ev("MYC_amp", "amplification", "present")],
        path,
        "v",
    )  # fmt: skip
    assert [u.event_id for u in d.uncommon] == ["3q_gain"]


def test_uncommon_is_strictly_below_ten_percent():
    path = make_path(
        tier("3q_gain", "gain", "after", 5, 6, 9),  # prevalence 0.09
        tier("5p_gain", "gain", "after", 8, 9, 10),  # prevalence 0.10 exactly
    )
    d = compute_departures(
        [ev("3q_gain", "gain", "ambiguous"), ev("5p_gain", "gain", "after")], path, "v"
    )
    assert [u.event_id for u in d.uncommon] == ["3q_gain"]
    assert d.uncommon[0].n_with_event == 9 and d.uncommon[0].prevalence == 0.09


def test_uncommon_ordered_lowest_prevalence_first():
    path = make_path(
        tier("3q_gain", "gain", "after", 5, 6, 9),
        tier("5p_gain", "gain", "after", 3, 4, 4),
    )
    d = compute_departures(
        [ev("3q_gain", "gain", "after"), ev("5p_gain", "gain", "after"),
         ev("2p_gain", "gain", "after")],
        path,
        "v",
    )  # fmt: skip
    # 2p_gain is absent from the path: not listed
    assert [u.event_id for u in d.uncommon] == ["5p_gain", "3q_gain"]


def test_matches_follow_tumour_order():
    path = make_path(
        tier("8q_gain", "gain", "after", 41, 50, 60),
        tier("17p_loss", "loss", "before", 45, 50, 60),
    )
    d = compute_departures(
        [ev("17p_loss", "loss", "before"), ev("8q_gain", "gain", "after")], path, "v"
    )
    assert d.matches == ["17p_loss", "8q_gain"] and d.timing_unlike == []


def test_path_events_statuses():
    path = make_path(
        tier("17p_loss", "loss", "before", 45, 50, 60),
        tier("8q_gain", "gain", "after", 41, 50, 60),
        tier("1q_gain", "gain", "after", 41, 50, 60),
        tier("3p_loss", "loss", "after", 41, 50, 60),
        tier("9q_gain", "gain", "after", 11, 20, 25),  # coin flip: not listed
        tier("9p_loh", "loh", "after", 30, 30, 30),  # never listed
    )
    d = compute_departures(
        [
            ev("17p_loss", "loss", "before"),
            ev("8q_gain", "gain", "before"),
            ev("1q_gain", "gain", "ambiguous"),
        ],
        path,
        "v",
    )
    assert {p.event_id: p.status for p in d.path_events} == {
        "17p_loss": "same_side",
        "8q_gain": "other_side",
        "1q_gain": "ambiguous",
        "3p_loss": "lacks",
    }
    assert [p.event_id for p in d.path_events] == ["17p_loss", "8q_gain", "1q_gain", "3p_loss"]
    p = d.path_events[1]
    assert (p.kind, p.type_tier, p.prevalence, p.n_timed) == ("gain", "after", 0.6, 50)


def test_all_ambiguous_tumour():
    path = make_path(
        tier("8q_gain", "gain", "after", 41, 50, 60),
        tier("3p_loss", "loss", "after", 41, 50, 60),
    )
    d = compute_departures([ev("8q_gain", "gain", "ambiguous")], path, "v")
    assert d.timing_unlike == [] and d.matches == []
    assert {p.event_id: p.status for p in d.path_events} == {
        "8q_gain": "ambiguous",
        "3p_loss": "lacks",
    }


def test_type_gain_timing_shares():
    path = make_path(
        tier("8q_gain", "gain", "after", 41, 50, 60),
        tier("1q_gain", "gain", "before", 30, 40, 50),
        tier("9q_gain", "gain", "after", 11, 20, 25),  # coin flip still listed
        tier("17p_loss", "loss", "before", 45, 50, 60),
        tier("9p_loh", "loh", "after", 30, 30, 30),
    )
    d = compute_departures([], path, "v")
    got = {g.event_id: (g.share_before, g.share_after) for g in d.type_gain_timing}
    assert list(got) == ["8q_gain", "1q_gain", "9q_gain"]  # path order, gains only
    assert got["8q_gain"] == pytest.approx((0.09, 0.41))  # 9 before, 41 after, of 100
    assert got["1q_gain"] == pytest.approx((0.30, 0.10))
    assert got["9q_gain"] == pytest.approx((0.09, 0.11))


def test_no_path_gives_no_departures():
    r = reading(doubled(), cancer_type="NOT_A_TYPE")
    assert r.status == "labels_only" and r.departures is None


def test_placed_reading_saves_departures_with_paths_version(monkeypatch):
    patch_luad_path(monkeypatch)
    r = reading(doubled_with_17p_loss())
    assert r.status == "placed" and r.departures is not None
    assert r.departures.paths_version == load_evolution_paths().version
    assert r.departures.cancer_type == "LUAD" and r.departures.n_doubled == 50
    # contents come from the patched path: 17p loss is a coin flip (10 of 20 timed votes), so it
    # is not placed; 8q gain is clearly after (16 of 20), so it is, and its timing is 4 and 16 / 50
    d = r.departures
    assert d.timing_unlike == [] and d.matches == []
    assert [(p.event_id, p.status) for p in d.path_events] == [("8q_gain", "lacks")]
    assert d.uncommon == []  # prevalence 0.4
    assert [(g.event_id, g.share_before, g.share_after) for g in d.type_gain_timing] == [
        ("8q_gain", pytest.approx(0.08), pytest.approx(0.32))
    ]


def test_old_reading_without_key_loads():
    data = placed().model_dump()
    data.pop("departures", None)
    assert EvolutionReading.model_validate(data).departures is None
