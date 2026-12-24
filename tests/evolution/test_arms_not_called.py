"""An arm Onca could not call, or calls gained, is never said to lack its event (EVO-2)."""

from __future__ import annotations

import pytest

from onca.annotation import arms
from onca.evolution.display import (
    differs_summary,
    evolution_line,
    validated_departure_counts,
)
from onca.evolution.paths import CancerTypePath
from onca.evolution.reading import EvolutionReading
from onca.genome import AUTOSOMES, GenomeBuild
from onca.models import TumourProfile
from tests.evolution.test_departures import tier
from tests.evolution.test_reading import _assess, _run
from tests.helpers import make_profile

ARMS = {a.name: a for a in arms(GenomeBuild.GRCH38)}


def genome(
    states: dict[str, list[tuple[float, int, int | None]]], missing: tuple[str, ...] = ()
) -> TumourProfile:
    """Every autosome arm at 2:1 (three copies, so the baseline is 3) except the named ones,
    given as (share of the arm, major, minor) pieces; `missing` arms have no segments."""
    specs = []
    for a in ARMS.values():
        if a.chromosome not in AUTOSOMES or a.name in missing:
            continue
        start = a.start
        pieces = states.get(a.name, [(1.0, 2, 1)])
        for i, (share, major, minor) in enumerate(pieces):
            last = i == len(pieces) - 1
            end = a.end if last else start + int((a.end - a.start) * share)
            if minor is None:
                specs.append((a.chromosome, start, end, float(major), None, None))
            else:
                specs.append((a.chromosome, start, end, float(major + minor), major, minor))
            start = end + 1
    return make_profile(specs)


def place_on(
    profile: TumourProfile, monkeypatch: pytest.MonkeyPatch, *events: tuple[str, str]
) -> EvolutionReading:
    """Placed on a made-up LUAD path whose after-doubling events are `events`."""
    path = CancerTypePath(
        cancer_type="LUAD",
        n_doubled=100,
        n_total=200,
        events=[tier(e, kind, "after", 41, 50, 60) for e, kind in events],
    )
    calls = _run(profile).tool_results["aneuploidy"].data["calls"]
    return _assess(profile, calls, monkeypatch, paths_update={"paths": {"LUAD": path}})


def statuses(r: EvolutionReading) -> dict[str, str]:
    assert r.departures is not None
    return {p.event_id: p.status for p in r.departures.path_events}


def next_ids(r: EvolutionReading) -> list[str]:
    return [n.event_id for n in r.next_events]


def test_uncalled_arms_are_not_said_to_lack_the_event(monkeypatch):
    # 5p has no segments; 8q is 3:2 (gained) over 70% of its length, so neither arm is called.
    # 7p is unchanged, so its gain really is absent.
    profile = genome({"8q": [(0.7, 3, 2), (0.3, 2, 1)]}, missing=("5p",))
    calls = _run(profile).tool_results["aneuploidy"].data["calls"]
    assert (calls["5p"], calls["8q"], calls["7p"]) == ("not_called", "not_called", "neutral")
    r = place_on(
        profile,
        monkeypatch,
        ("5p_gain", "gain"),
        ("8q_gain", "gain"),
        ("7p_gain", "gain"),
        ("5p_loss", "loss"),
        ("7p_loss", "loss"),
    )
    assert next_ids(r) == ["7p_gain"]
    assert statuses(r) == {
        "5p_gain": "not_assessed",
        "8q_gain": "not_assessed",
        "7p_gain": "lacks",
        "5p_loss": "not_assessed",
        "7p_loss": "lacks",
    }


def test_arm_called_gained_but_read_as_loh_is_not_said_to_lack_the_gain(monkeypatch):
    profile = genome({"1q": [(1.0, 4, 0)]})
    assert _run(profile).tool_results["aneuploidy"].data["calls"]["1q"] == "gain"
    r = place_on(profile, monkeypatch, ("1q_gain", "gain"), ("7p_gain", "gain"))
    assert [(e.event_id, e.label) for e in r.events] == [("1q_loh", "before")]
    assert next_ids(r) == ["7p_gain"]
    assert statuses(r) == {"1q_gain": "ambiguous", "7p_gain": "lacks"}


def test_loh_not_said_absent_where_it_could_not_be_called(monkeypatch):
    # 9p: LOH over half the arm, between the two cut-offs. 3p: no segments. 4p: no allele data.
    # 17p: both alleles kept, so its LOH really is absent.
    profile = genome({"9p": [(0.5, 2, 0), (0.5, 2, 1)], "4p": [(1.0, 3, None)]}, missing=("3p",))
    r = place_on(
        profile,
        monkeypatch,
        ("9p_loh", "loh"),
        ("3p_loh", "loh"),
        ("4p_loh", "loh"),
        ("17p_loh", "loh"),
    )
    assert next_ids(r) == ["17p_loh"]


def test_no_called_arm_is_not_a_count_of_zero(monkeypatch):
    every = tuple(ARMS)
    # Only the first 40% of each arm has a segment, below the half an arm call needs.
    specs = [
        (a.chromosome, a.start, a.start + (a.end - a.start) * 4 // 10, 4.0, 2.0, 2.0)
        for a in ARMS.values()
        if a.chromosome in AUTOSOMES
    ]
    calls = {a: "not_called" for a in every}
    path = CancerTypePath(
        cancer_type="LUAD",
        n_doubled=100,
        n_total=200,
        events=[tier("5p_gain", "gain", "after", 41, 50, 60)],
    )
    r = _assess(make_profile(specs), calls, monkeypatch, paths_update={"paths": {"LUAD": path}})
    assert statuses(r) == {"5p_gain": "not_assessed"} and r.events == []
    assert validated_departure_counts(r) is None
    summary = differs_summary(r)
    assert summary is not None and summary.endswith("no chromosome arm could be called")
    assert "no chromosome arm could be called" in evolution_line(r)


def test_a_called_arm_without_events_still_counts_zero(monkeypatch):
    r = place_on(genome({}), monkeypatch, ("5p_gain", "gain"))
    assert statuses(r) == {"5p_gain": "lacks"}
    assert validated_departure_counts(r) == (0, 0)
