"""Input-quality (QC) verdict: does this copy-number profile look trustworthy enough to analyse?

Pure functions over a ``TumourProfile``. Thresholds live in the packaged registry
``data/qc_checks.json`` and are drafts until approved (``approval_commit``)."""

from __future__ import annotations

import json
from collections import defaultdict
from collections.abc import Sequence
from functools import cache
from importlib.resources import files
from typing import Literal

from pydantic import BaseModel, ConfigDict

from onca.annotation import arms
from onca.models import CopyNumberSegment, TumourProfile
from onca.tools.genome_state import autosomal_segments, segment_weighted_ploidy

QCStatus = Literal["passed", "warning", "failed", "not_checked"]
QCVerdictLevel = Literal["passes", "passes_with_warnings", "fails"]

NOT_RUN: tuple[str, ...] = (
    "array noise (MAPD)",
    "logR/BAF disagreement",
    "contamination",
    "structural-variant support",
    "goodness of fit",
)

DEEP_DELETION_NOTE = "Deep deletions may be missed at this purity."
MB = 1_000_000


class QCCheck(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str
    title: str
    status: QCStatus
    value: float | int | None
    threshold: str
    sentence: str
    source: str
    reason: str | None = None  # why the check was not run


class QCVerdict(BaseModel):
    model_config = ConfigDict(extra="forbid")

    verdict: QCVerdictLevel
    checks: list[QCCheck]
    not_run: list[str]
    thresholds_approved: bool
    registry_version: str
    purity: float | None
    deep_deletion_purity_note: bool


class FragileSite(BaseModel):
    model_config = ConfigDict(extra="forbid")

    gene: str
    chromosome: str
    start: int
    end: int


class QCCheckSpec(BaseModel):
    model_config = ConfigDict(extra="forbid")

    title: str
    source: str
    thresholds: dict[str, float]


class QCRegistry(BaseModel):
    model_config = ConfigDict(extra="forbid")

    version: str
    approval_commit: str | None
    checks: dict[str, QCCheckSpec]
    fragile_sites: dict[str, list[FragileSite]]  # keyed by build ("GRCh37", "GRCh38")
    fragile_sites_source: str


@cache
def load_qc_registry() -> QCRegistry:
    text = files("onca").joinpath("data", "qc_checks.json").read_text()
    return QCRegistry.model_validate(json.loads(text))


def roll_up(checks: Sequence[QCCheck]) -> QCVerdictLevel:
    """The worst status wins; checks that were not run do not count."""
    statuses = {c.status for c in checks}
    if "failed" in statuses:
        return "fails"
    if "warning" in statuses:
        return "passes_with_warnings"
    return "passes"


def _allele_known(profile: TumourProfile, segs: Sequence[CopyNumberSegment]) -> bool:
    return profile.has_allele_specific and any(s.major_cn is not None for s in segs)


def _hd_segments(segs: Sequence[CopyNumberSegment]) -> list[CopyNumberSegment]:
    return [s for s in segs if round(s.total_cn) == 0]


def _modal_major_cn(segs: Sequence[CopyNumberSegment]) -> int:
    """Length-weighted most common rounded major copy number (ties go to the higher value)."""
    length: dict[int, int] = defaultdict(int)
    for s in segs:
        if s.major_cn is not None:
            length[round(s.major_cn)] += s.length
    return max(length, key=lambda k: (length[k], k))


def _worst_arm_hd(segs: Sequence[CopyNumberSegment], profile: TumourProfile) -> tuple[str, float]:
    """The arm with the largest fraction of its length homozygously deleted: (name, fraction)."""
    hds = _hd_segments(segs)
    best = ("", 0.0)
    for arm in arms(profile.build):
        covered = sum(
            max(0, min(s.end, arm.end) - max(s.start, arm.start) + 1)
            for s in hds
            if s.chromosome == arm.chromosome
        )
        if covered / arm.length > best[1]:
            best = (arm.name, covered / arm.length)
    return best


def _impossible_fit(profile: TumourProfile, spec: QCCheckSpec) -> QCCheck:
    t = spec.thresholds
    segs = autosomal_segments(profile)
    hds = _hd_segments(segs)
    largest_mb = max((s.length for s in hds), default=0) / MB
    total_mb = sum(s.length for s in hds) / MB
    arm_name, arm_frac = _worst_arm_hd(segs, profile)

    # (fired, measured value, plain-English sentence) per rule, in reporting order
    rules: list[tuple[bool, float | int, str]] = []
    if _allele_known(profile, segs):
        modal = _modal_major_cn(segs)
        rules.append(
            (
                modal == 0,
                modal,
                "Most of the genome has no copy of either parental allele, which cannot be "
                "a real tumour fit.",
            )
        )
    rules.append(
        (
            largest_mb >= t["hd_largest_mb"],
            round(largest_mb, 1),
            f"The largest homozygous deletion is {largest_mb:.1f} Mb, bigger than a real "
            "deletion is expected to be.",
        )
    )
    rules.append(
        (
            total_mb >= t["hd_total_mb"],
            round(total_mb, 1),
            f"{total_mb:.1f} Mb of the genome is homozygously deleted in total, more than "
            "a real tumour usually shows.",
        )
    )
    rules.append(
        (
            arm_frac >= t["arm_hd_fraction"],
            round(arm_frac, 3),
            f"Arm {arm_name} is {arm_frac:.0%} homozygously deleted, which is implausible.",
        )
    )
    if profile.ploidy is not None:
        seg_ploidy = segment_weighted_ploidy(segs)
        diff = abs(profile.ploidy - seg_ploidy)
        rules.append(
            (
                diff > t["ploidy_tolerance"],
                round(diff, 2),
                f"The supplied ploidy ({profile.ploidy:.2f}) differs from the ploidy of the "
                f"segments ({seg_ploidy:.2f}) by more than {t['ploidy_tolerance']:g}.",
            )
        )
    fired = next((r for r in rules if r[0]), None)
    return QCCheck(
        id="impossible_fit",
        title=spec.title,
        status="failed" if fired else "passed",
        value=(fired or rules[0])[1],
        threshold=(
            f"homozygous deletion of {t['hd_largest_mb']:g} Mb or more in one segment, "
            f"{t['hd_total_mb']:g} Mb or more in total, or {t['arm_hd_fraction']:.0%} of an "
            f"arm; most common major copy number of 0; supplied ploidy off by more than "
            f"{t['ploidy_tolerance']:g}"
        ),
        sentence=fired[2]
        if fired
        else "The copy-number fit shows nothing biologically impossible.",
        source=spec.source,
    )


def _low_purity(profile: TumourProfile, spec: QCCheckSpec) -> QCCheck:
    t = spec.thresholds
    threshold = f"purity below {t['warn_below']:g}"
    if profile.purity is None:
        return QCCheck(
            id="low_purity",
            title=spec.title,
            status="not_checked",
            value=None,
            threshold=threshold,
            sentence="Tumour purity was not supplied, so it could not be checked.",
            source=spec.source,
            reason="purity not supplied",
        )
    low = profile.purity < t["warn_below"]
    note = profile.purity <= t["deep_deletion_note_at_or_below"]
    if low:
        sentence = (
            f"Tumour purity is {profile.purity:.0%}, which is low; copy-number calls are "
            f"less reliable. {DEEP_DELETION_NOTE}"
        )
    elif note:
        sentence = f"Tumour purity is {profile.purity:.0%}. {DEEP_DELETION_NOTE}"
    else:
        sentence = f"Tumour purity is {profile.purity:.0%}, which is adequate."
    return QCCheck(
        id="low_purity",
        title=spec.title,
        status="warning" if low else "passed",
        value=profile.purity,
        threshold=threshold,
        sentence=sentence,
        source=spec.source,
    )


def _near_normal(profile: TumourProfile, spec: QCCheckSpec) -> QCCheck:
    t = spec.thresholds
    segs = autosomal_segments(profile)
    if _allele_known(profile, segs):
        diploid = sum(
            s.length
            for s in segs
            if s.major_cn is not None
            and s.minor_cn is not None
            and round(s.major_cn) == 1
            and round(s.minor_cn) == 1
        )
        known = sum(s.length for s in segs if s.major_cn is not None)
        fraction = diploid / known
        basis = "1+1 (one copy of each parental allele)"
    else:
        total = sum(s.length for s in segs)
        fraction = sum(s.length for s in segs if round(s.total_cn) == 2) / total
        basis = "a total copy number of 2 (this input has no allele-specific copy numbers)"
    flat = fraction >= t["diploid_fraction"]
    return QCCheck(
        id="near_normal",
        title=spec.title,
        status="warning" if flat else "passed",
        value=round(fraction, 4),
        threshold=f"{t['diploid_fraction']:.0%} or more of the autosomes at {basis}",
        sentence=(
            f"{fraction:.1%} of the autosomes are at {basis}, so this profile looks close to "
            "normal; the tumour may be mostly normal cells or the call may have missed it."
            if flat
            else f"{fraction:.1%} of the autosomes are at {basis}, so the profile is not flat."
        ),
        source=spec.source,
    )


def assess_quality(profile: TumourProfile, wgd_call: bool | None) -> QCVerdict:
    """Run the input-quality checks on a profile and roll them up into a verdict."""
    reg = load_qc_registry()
    checks = [
        _impossible_fit(profile, reg.checks["impossible_fit"]),
        _low_purity(profile, reg.checks["low_purity"]),
        _near_normal(profile, reg.checks["near_normal"]),
    ]
    note_at = reg.checks["low_purity"].thresholds["deep_deletion_note_at_or_below"]
    return QCVerdict(
        verdict=roll_up(checks),
        checks=checks,
        not_run=list(NOT_RUN),
        thresholds_approved=reg.approval_commit is not None,
        registry_version=reg.version,
        purity=profile.purity,
        deep_deletion_purity_note=profile.purity is not None and profile.purity <= note_at,
    )
