"""Arm-level copy-number calls and aneuploidy score (Taylor et al., Cancer Cell 2018)."""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from onca import params as P
from onca.annotation import TAYLOR_ARMS, arms
from onca.errors import InsufficientDataError
from onca.evidence.model import (
    Pointer,
    Source,
    ToolEvidence,
    custom_note,
    make_finding,
    param_text,
)
from onca.evidence.segments import segment_id
from onca.models import InputField, TumourProfile
from onca.precision import display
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
        border = P.value(params, "arm.borderline")
        rule = (
            f"gain when >= {param_text('arm.altered_fraction', altered)}"
            f"{custom_note('arm.altered_fraction', altered)} of the arm is at baseline + "
            f"{param_text('arm.gain_offset', gain_off)}{custom_note('arm.gain_offset', gain_off)}"
            f" copies or more; loss likewise at baseline - "
            f"{param_text('arm.loss_offset', loss_off)}{custom_note('arm.loss_offset', loss_off)}"
            f" or fewer; neutral when < {param_text('arm.neutral_fraction', neutral)}"
            f"{custom_note('arm.neutral_fraction', neutral)} is gained and < "
            f"{param_text('arm.neutral_fraction', neutral)} is lost; not called below "
            f"{param_text('arm.min_coverage', min_cov)}"
            f"{custom_note('arm.min_coverage', min_cov)} coverage or in between"
        )
        calls: dict[str, str] = {}
        rows: list[dict[str, Any]] = []
        findings = []
        for arm in arms(profile.build):
            covered = gained = lost = 0
            cn_bases = 0.0
            idx: list[int] = []
            for i, s in enumerate(profile.segments):
                if s.chromosome != arm.chromosome:
                    continue
                ov = overlap(s.start, s.end, arm.start, arm.end)
                covered += ov
                if ov > 0:
                    cn_bases += ov * s.total_cn
                    idx.append(i)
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
            call = calls[arm.name]
            if covered / arm.length < min_cov:
                margin = None
            elif call == "gain":
                margin = g - altered
            elif call == "loss":
                margin = lo - altered
            elif call == "neutral":
                margin = neutral - max(g, lo)
            else:
                margin = max(g, lo) - altered
            borderline = None if margin is None else abs(margin) <= border
            rows.append(
                {
                    "arm": arm.name,
                    "chromosome": arm.chromosome,
                    "start": arm.start,
                    "end": arm.end,
                    "covered_fraction": covered / arm.length,
                    "weighted_cn": (cn_bases / covered) if covered else None,
                    "gained_fraction": g,
                    "lost_fraction": lo,
                    "call": call,
                    "margin": margin,
                    "borderline": borderline,
                    "called": call != "not_called",
                }
            )
            findings.append(
                make_finding(
                    kind="text",
                    value=call,
                    id=f"arm:{arm.name}",
                    title=f"Arm {arm.name}: {call.replace('_', ' ')}",
                    tool=self.name,
                    call=call,
                    rule=rule,
                    threshold=neutral if call == "neutral" else altered,
                    margin=margin,
                    margin_units="fraction of arm length",
                    borderline=borderline,
                    borderline_margin=border,
                    evidence=[
                        Pointer(
                            table="segments",
                            key_column="segment_id",
                            keys=[segment_id(i) for i in idx],
                        ),
                        Pointer(table="arms", key_column="arm", keys=[arm.name]),
                    ],
                    source=Source(input_columns=["total_cn"], citation=self.citation),
                )
            )
        gained_arms = [a for a in TAYLOR_ARMS if calls[a] == "gain"]
        lost_arms = [a for a in TAYLOR_ARMS if calls[a] == "loss"]
        called = sum(1 for v in calls.values() if v != "not_called")
        # Nothing measured is not a score of 0. Arms that are covered but altered in part are
        # measured, so they keep their score.
        if all(r["covered_fraction"] < min_cov for r in rows):
            raise InsufficientDataError(
                "No chromosome arm could be called, so there is no aneuploidy score: 0 of "
                f"{len(rows)} arms have segments over at least {display('fraction', min_cov)} "
                "of their length."
            )
        score = len(gained_arms) + len(lost_arms)
        parts = []
        if gained_arms:
            parts.append("gains of " + ", ".join(gained_arms[:SHOWN]))
        if lost_arms:
            parts.append("losses of " + ", ".join(lost_arms[:SHOWN]))
        detail = f", including {' and '.join(parts)}" if parts else ""
        findings.append(
            make_finding(
                kind="count",
                value=score,
                id="aneuploidy_score",
                title="Aneuploidy score",
                tool=self.name,
                call=str(score),
                rule="the number of arms called as gained or lost; " + rule,
                evidence=[
                    Pointer(table="arms", key_column="arm", keys=gained_arms + lost_arms),
                ],
                source=Source(input_columns=["total_cn"], citation=self.citation),
            )
        )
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
            evidence=ToolEvidence(findings=findings, arms=rows),
        )
