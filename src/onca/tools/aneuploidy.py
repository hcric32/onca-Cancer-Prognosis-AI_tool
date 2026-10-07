"""Arm-level copy-number calls and aneuploidy score (Taylor et al., Cancer Cell 2018)."""

from __future__ import annotations

from collections.abc import Mapping

from onca import params as P
from onca.annotation import TAYLOR_ARMS, arms
from onca.models import InputField, TumourProfile
from onca.tools.base import Param, ToolOutput
from onca.tools.genome_state import ploidy_and_baseline

# Defaults; must equal the matching PARAMS[...].default in onca.params.
ARM_ALTERED = 0.8
ARM_NEUTRAL = 0.2
ARM_MIN_COVERAGE = 0.5
FEW_ARMS = 30
SHOWN = 5


def overlap(seg_start: int, seg_end: int, start: int, end: int) -> int:
    return max(0, min(seg_end, end) - max(seg_start, start) + 1)


class AneuploidyTool:
    name = "aneuploidy"
    title = "Arm-level aneuploidy"
    version = "1.0.0"
    citation = (
        "Taylor et al., Cancer Cell 2018: an arm is gained or lost when ≥80% of it is altered "
        "in one direction and neutral when <20% is altered; the aneuploidy score counts "
        "altered arms (0-39)."
    )
    requires = frozenset({InputField.ABSOLUTE_CN})

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        _, baseline = ploidy_and_baseline(profile)
        gain_off = P.value(params, "arm.gain_offset")
        loss_off = P.value(params, "arm.loss_offset")
        altered = P.value(params, "arm.altered_fraction")
        neutral = P.value(params, "arm.neutral_fraction")
        min_cov = P.value(params, "arm.min_coverage")
        calls: dict[str, str] = {}
        for arm in arms(profile.build):
            covered = gained = lost = 0
            for s in profile.segments:
                if s.chromosome != arm.chromosome:
                    continue
                ov = overlap(s.start, s.end, arm.start, arm.end)
                covered += ov
                if s.total_cn >= baseline + gain_off:
                    gained += ov
                elif s.total_cn <= baseline - loss_off:
                    lost += ov
            g, lo = gained / arm.length, lost / arm.length
            if covered / arm.length < min_cov:
                calls[arm.name] = "not_called"
            elif g >= altered:
                calls[arm.name] = "gain"
            elif lo >= altered:
                calls[arm.name] = "loss"
            elif g < neutral and lo < neutral:
                calls[arm.name] = "neutral"
            else:
                calls[arm.name] = "not_called"
        gained_arms = [a for a in TAYLOR_ARMS if calls[a] == "gain"]
        lost_arms = [a for a in TAYLOR_ARMS if calls[a] == "loss"]
        called = sum(1 for v in calls.values() if v != "not_called")
        score = len(gained_arms) + len(lost_arms)
        parts = []
        if gained_arms:
            parts.append("gains of " + ", ".join(gained_arms[:SHOWN]))
        if lost_arms:
            parts.append("losses of " + ", ".join(lost_arms[:SHOWN]))
        detail = f", including {' and '.join(parts)}" if parts else ""
        return ToolOutput(
            data={
                "score": score,
                "arms_called": called,
                "calls": calls,
                "gained_arms": gained_arms,
                "lost_arms": lost_arms,
            },
            summary=(
                f"{score} of {called} callable chromosome arms are altered relative to a "
                f"baseline of {baseline} copies (aneuploidy score {score}){detail}."
            ),
            qc_flags=["few_arms_called"] if called < FEW_ARMS else [],
        )
