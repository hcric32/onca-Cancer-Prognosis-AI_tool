"""Per-arm allele states, per-arm LOH and the timing-label rule (single doubling)."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping, Sequence

from onca.annotation import arms
from onca.evolution.model import ArmState, EventKind, LohCall, PathEvent, TimingLabel
from onca.genome import AUTOSOMES
from onca.models import TumourProfile
from onca.tools.aneuploidy import overlap

MIN_COVERAGE = 0.5
HIGH_PLOIDY = 5.5
MIXED = "the arm has mixed or missing allele states"
ROUTES = "more than one route explains this state"
LOH_ROUTES = "LOH may have come before or after doubling"
SECOND_DOUBLING = "possible second doubling"


def arm_states(
    profile: TumourProfile,
    arm_calls: Mapping[str, str],
    dominant_fraction: float,
    loh_altered: float,
    loh_neutral: float,
) -> list[ArmState]:
    states: list[ArmState] = []
    for arm in arms(profile.build):
        if arm.chromosome not in AUTOSOMES:
            continue
        share: dict[tuple[int, int], int] = defaultdict(int)
        covered = loh_len = 0
        missing = False
        for s in profile.segments:
            if s.chromosome != arm.chromosome:
                continue
            ov = overlap(s.start, s.end, arm.start, arm.end)
            if ov == 0:
                continue
            covered += ov
            if s.major_cn is None or s.minor_cn is None:
                missing = True
                continue
            key = (round(s.major_cn), round(s.minor_cn))
            share[key] += ov
            if key[1] == 0 and key[0] >= 1:
                loh_len += ov
        major: int | None = None
        minor: int | None = None
        top_share = 0.0
        if share and covered:
            top_state = max(share, key=lambda k: (share[k], k))
            top_share = share[top_state] / covered
            if not missing and top_share >= dominant_fraction:
                major, minor = top_state
        loh: LohCall = "not_called"
        if covered and covered / arm.length >= MIN_COVERAGE:
            loh_share = loh_len / covered
            if loh_share >= loh_altered:
                loh = "loh"
            elif loh_share < loh_neutral:
                loh = "no_loh"
        call = arm_calls.get(arm.name, "not_called")
        states.append(
            ArmState(
                arm=arm.name,
                major=major,
                minor=minor,
                dominant_fraction=top_share,
                arm_call=call,
                loh_call=loh,
                copy_neutral_loh=loh == "loh" and call == "neutral",
            )
        )
    return states


def label_gain(s: ArmState) -> tuple[TimingLabel, str | None]:
    if s.major is None or s.minor is None:
        return "ambiguous", MIXED
    if s.major % 2 == 1:
        return "after", None
    if s.minor % 2 == 0:
        return "before", None
    return "ambiguous", ROUTES


def label_loss(s: ArmState) -> tuple[TimingLabel, str | None]:
    if s.major is None or s.minor is None:
        return "ambiguous", MIXED
    if s.minor >= 1:
        return "after", None
    if s.major == 2:
        return "before", None
    if s.major % 2 == 1:
        return "after", None
    return "ambiguous", ROUTES


def label_loh(s: ArmState) -> tuple[TimingLabel, str | None]:
    if s.major is None or s.minor is None:
        return "ambiguous", MIXED
    if s.minor != 0:
        return "ambiguous", ROUTES
    if s.major % 2 == 0:
        return "before", None
    return "ambiguous", LOH_ROUTES


def arm_events(
    states: Sequence[ArmState], ploidy: float, high_ploidy: float = HIGH_PLOIDY
) -> list[PathEvent]:
    doubled_twice = ploidy > high_ploidy
    events: list[PathEvent] = []

    def add(s: ArmState, kind: EventKind, result: tuple[TimingLabel, str | None]) -> None:
        label, reason = ("ambiguous", SECOND_DOUBLING) if doubled_twice else result
        events.append(
            PathEvent(
                event_id=f"{s.arm}_{kind}",
                kind=kind,
                label=label,
                reason=reason,
                validated=False,
                counts=False,
            )
        )

    for s in states:
        if s.arm_call == "gain":
            add(s, "gain", label_gain(s))
        elif s.arm_call == "loss":
            add(s, "loss", label_loss(s))
        if s.loh_call == "loh":
            add(s, "loh", label_loh(s))
    return events
