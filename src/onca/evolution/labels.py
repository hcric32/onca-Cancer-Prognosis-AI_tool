"""Per-arm allele states, per-arm LOH and the timing-label rule (single doubling)."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping, Sequence
from typing import Literal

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
# Arm gain/loss calls are made against round(ploidy); in a doubled tumour the arm's allele state,
# not that baseline, decides whether anything changed beyond the doubling (owner decision
# 2026-11-28).
DOUBLED_GENOME_GAIN = (
    "gain relative to ploidy only; no allele is above the doubled genome's 2 copies"
)
DOUBLED_GENOME_LOSS = (
    "loss relative to ploidy only; the arm keeps at least the doubled genome's 4 copies"
)
# Check 1 timed gains only at major copy number 3 and 4; above that the rule is untested.
TESTED_GAIN_MAJORS = (3, 4)
UNTESTED_STATE = "outside the allele states the timing check tested (major copy number 3-4)"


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
        covered = loh_len = unknown_len = 0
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
                unknown_len += ov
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
            elif loh_share + unknown_len / covered < loh_neutral:  # no allele data: unknown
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


def doubled_cnloh(s: ArmState) -> bool:
    """A gain-called arm at an even major >= 4 with no minor allele (e.g. 4:0): the simplest
    history is copy-neutral LOH before doubling (2:0 -> 4:0), not a gain."""
    return s.major is not None and s.major >= 4 and s.major % 2 == 0 and s.minor == 0


def not_absent(states: Sequence[ArmState]) -> dict[str, Literal["not_assessed", "ambiguous"]]:
    """Arm event ids that a tumour without such an event still cannot be said to lack.

    "not_assessed": the arm's call (or its LOH call) could not be made, for low coverage or a
    change over only part of the arm. "ambiguous": the arm is called gained but read as LOH
    before doubling (`doubled_cnloh`), so it has no gain event of its own."""
    out: dict[str, Literal["not_assessed", "ambiguous"]] = {}
    for s in states:
        if s.arm_call == "not_called":
            out[f"{s.arm}_gain"] = out[f"{s.arm}_loss"] = "not_assessed"
        elif s.arm_call == "gain" and doubled_cnloh(s):
            out[f"{s.arm}_gain"] = "ambiguous"
        if s.loh_call == "not_called":
            out[f"{s.arm}_loh"] = "not_assessed"
    return out


def label_gain(s: ArmState) -> tuple[TimingLabel, str | None]:
    if s.major is None or s.minor is None:
        return "ambiguous", MIXED
    if s.major <= 2:
        return "ambiguous", DOUBLED_GENOME_GAIN
    note = None if s.major in TESTED_GAIN_MAJORS else UNTESTED_STATE
    if s.major % 2 == 1:
        return "after", note
    if s.minor % 2 == 0:
        return "before", note
    return "ambiguous", ROUTES


def label_loss(s: ArmState) -> tuple[TimingLabel, str | None]:
    if s.major is None or s.minor is None:
        return "ambiguous", MIXED
    if s.major + s.minor >= 4:
        return "ambiguous", DOUBLED_GENOME_LOSS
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
    """Timing events of a doubled tumour (callers run this only after doubling is called).

    A gain-called arm at 4:0-type states becomes one LOH event (copy-neutral LOH before
    doubling), never a gain; gain/loss calls whose allele state shows no change beyond the
    doubled genome stay as events but are ambiguous with a plain reason, so they never count."""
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
        cnloh = s.arm_call == "gain" and doubled_cnloh(s)
        if s.arm_call == "gain" and not cnloh:
            add(s, "gain", label_gain(s))
        elif s.arm_call == "loss":
            add(s, "loss", label_loss(s))
        if s.loh_call == "loh" or cnloh:
            add(s, "loh", label_loh(s))
    return events
