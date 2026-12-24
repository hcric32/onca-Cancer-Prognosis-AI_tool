"""Input-quality (QC) verdict: does this copy-number profile look trustworthy enough to analyse?

Pure functions over a ``TumourProfile``. Thresholds live in the packaged registry
``data/qc_checks.json`` and are drafts until approved (``approval_commit``)."""

from __future__ import annotations

import json
from collections import defaultdict
from collections.abc import Sequence
from functools import cache
from importlib.resources import files
from typing import TYPE_CHECKING, Literal

from pydantic import BaseModel, ConfigDict

from onca.annotation import arms
from onca.genome import AUTOSOMES
from onca.models import CopyNumberSegment, TumourProfile
from onca.tools.genome_state import autosomal_segments, segment_weighted_ploidy

if TYPE_CHECKING:
    from onca.evidence.model import Finding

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
NO_AUTOSOMES_REASON = "no autosomal segments"
MB = 1_000_000


class QCMeasure(BaseModel):
    """A further named number a check measured, beside its main `value`."""

    model_config = ConfigDict(extra="forbid")

    id: str
    name: str
    value: float | int
    value_kind: str = "fraction"


class QCCheck(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str
    title: str
    status: QCStatus
    value: float | int | None
    # The onca.precision kind that formats `value` (the one place a number's form is set).
    value_kind: str = "count"
    threshold: str
    sentence: str
    source: str
    reason: str | None = None  # why the check was not run
    # Further numbers the check measured, each named (empty for a one-number check; absent from
    # results saved before 2026-12-05).
    measures: list[QCMeasure] = []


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
    rules: list[tuple[bool, float | int, str, str]] = []
    if _allele_known(profile, segs):
        modal = _modal_major_cn(segs)
        rules.append(
            (
                modal == 0,
                modal,
                "Most of the genome has no copy of either parental allele, which cannot be "
                "a real tumour fit.",
                "count",
            )
        )
    rules.append(
        (
            largest_mb >= t["hd_largest_mb"],
            round(largest_mb, 1),
            f"The largest homozygous deletion is {largest_mb:.1f} Mb, bigger than a real "
            "deletion is expected to be.",
            "megabases",
        )
    )
    rules.append(
        (
            total_mb >= t["hd_total_mb"],
            round(total_mb, 1),
            f"{total_mb:.1f} Mb of the genome is homozygously deleted in total, more than "
            "a real tumour usually shows.",
            "megabases",
        )
    )
    rules.append(
        (
            arm_frac >= t["arm_hd_fraction"],
            round(arm_frac, 3),
            f"Arm {arm_name} is {arm_frac:.0%} homozygously deleted, which is implausible.",
            "fraction",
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
                "ploidy",
            )
        )
    fired = next((r for r in rules if r[0]), None)
    return QCCheck(
        id="impossible_fit",
        title=spec.title,
        status="failed" if fired else "passed",
        value=fired[1] if fired else None,
        value_kind=(fired or rules[0])[3],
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
        value_kind="purity",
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
        fraction = diploid / known if known else 0.0
        basis = "1+1 (one copy of each parental allele)"
    else:
        total = sum(s.length for s in segs)
        fraction = sum(s.length for s in segs if round(s.total_cn) == 2) / total if total else 0.0
        basis = "a total copy number of 2 (this input has no allele-specific copy numbers)"
    flat = fraction >= t["diploid_fraction"]
    return QCCheck(
        id="near_normal",
        title=spec.title,
        status="warning" if flat else "passed",
        value=round(fraction, 4),
        value_kind="fraction",
        threshold=f"{t['diploid_fraction']:.0%} or more of the autosomes at {basis}",
        sentence=(
            f"{fraction:.1%} of the autosomes are at {basis}, so this profile looks close to "
            "normal; the tumour may be mostly normal cells or the call may have missed it."
            if flat
            else f"{fraction:.1%} of the autosomes are at {basis}, so the profile is not flat."
        ),
        source=spec.source,
    )


class HDSummary(BaseModel):
    """Homozygous deletions (autosomal, rounded total copy number 0) in a profile."""

    model_config = ConfigDict(extra="forbid")

    count: int  # all HD segments
    count_non_fragile: int  # those not overlapping a common fragile site
    total_bp: int
    largest_bp: int


def _at_fragile_site(s: CopyNumberSegment, sites: Sequence[FragileSite]) -> bool:
    return any(
        s.chromosome == f.chromosome and s.start <= f.end and s.end >= f.start for f in sites
    )


def hd_summary(profile: TumourProfile) -> HDSummary:
    """Count and size the homozygous deletions, and how many are away from fragile sites."""
    sites = load_qc_registry().fragile_sites.get(profile.build.value, [])
    hds = _hd_segments(autosomal_segments(profile))
    return HDSummary(
        count=len(hds),
        count_non_fragile=sum(1 for s in hds if not _at_fragile_site(s, sites)),
        total_bp=sum(s.length for s in hds),
        largest_bp=max((s.length for s in hds), default=0),
    )


COUNT_CALIBRATION_NOTE = "(count cut-off calibrated on SNP6 arrays)"
TARGETED_REASON = "input may be targeted; the count cut-off needs genome-wide segments"


def _noisy_profile(profile: TumourProfile, spec: QCCheckSpec) -> QCCheck:
    t = spec.thresholds
    cut = int(t["hd_count"])
    fail_at = int(t["fail_multiple"] * cut)
    total_cut = t["hd_total_mb"]
    hd = hd_summary(profile)
    total_mb = hd.total_bp / MB
    targeted = profile.source_format in ("facets", "cnvkit")
    calibrated = profile.source_format not in ("ascat", "gdc_ascat") and not targeted
    threshold = (
        f"{cut} or more homozygous deletions away from fragile sites ({fail_at} or more fails), "
        f"or more than {total_cut:g} Mb deleted in total"
    )
    count_fired = not targeted and hd.count_non_fragile >= cut
    total_fired = total_mb > total_cut
    if not targeted and hd.count_non_fragile >= fail_at:
        status: QCStatus = "failed"
    elif count_fired or total_fired:
        status = "warning"
    elif targeted:
        status = "not_checked"
    else:
        status = "passed"

    parts: list[str] = []
    if targeted:
        parts.append(
            "The count of homozygous deletions was not checked because the input may be targeted."
        )
    else:
        note = f" {COUNT_CALIBRATION_NOTE}" if calibrated else ""
        parts.append(
            f"The profile has {hd.count_non_fragile} homozygous deletions away from common "
            f"fragile sites ({hd.count} in all){note}."
        )
    parts.append(f"{total_mb:.1f} Mb is homozygously deleted in total.")
    if status == "failed":
        parts.append("That many separate deletions points to a noisy profile.")
    elif status == "warning":
        parts.append("This may mean the profile is noisy.")
    elif status == "passed":
        parts.append("This is within what a clean profile shows.")
    return QCCheck(
        id="noisy_profile",
        title=spec.title,
        status=status,
        value=hd.count_non_fragile,
        threshold=threshold,
        sentence=" ".join(parts),
        source=spec.source,
        reason=TARGETED_REASON if status == "not_checked" else None,
    )


def _purple_says_doubled(segs: Sequence[CopyNumberSegment], t: dict[str, float]) -> bool:
    """PURPLE rule: more than `purple_autosomes` autosomes with a length-weighted mean major
    copy number above `purple_major`."""
    weighted: dict[str, list[int]] = defaultdict(lambda: [0, 0])  # chromosome -> [sum, length]
    for s in segs:
        if s.major_cn is not None:
            weighted[s.chromosome][0] += round(s.major_cn * s.length)
            weighted[s.chromosome][1] += s.length
    high = sum(1 for tot, n in weighted.values() if n and tot / n > t["purple_major"])
    return high > t["purple_autosomes"]


DOUBLING_ZERO_NAME = "share of the genome with an allele at 0"
DOUBLING_ODD_EVEN_NAME = "share of the genome with one odd and one even allele"
# What a check's main `value` measures, where its title alone does not say (the doubling check
# can warn on either share, or on the rules disagreeing, so its number must be named).
VALUE_NAMES = {"doubling_ambiguity": DOUBLING_ZERO_NAME}


def check_value_name(c: QCCheck) -> str | None:
    """What the check's main value measures, or None when its title says it."""
    return VALUE_NAMES.get(c.id)


def _doubling_ambiguity(
    profile: TumourProfile, spec: QCCheckSpec, wgd_call: bool | None
) -> QCCheck:
    t = spec.thresholds
    limit = "Onca cannot detect an undoubled call that should be doubled."
    threshold = (
        f"on a doubled call: {t['zero_allele_fraction']:.0%} or less of the genome with an "
        f"allele at 0, or {t['odd_even_fraction']:.0%} or less with one odd and one even "
        "allele; on any call: the doubling rules disagree"
    )
    segs = autosomal_segments(profile)
    known = [s for s in segs if s.major_cn is not None and s.minor_cn is not None]
    if not _allele_known(profile, segs) or not known:
        return QCCheck(
            id="doubling_ambiguity",
            title=spec.title,
            status="not_checked",
            value=None,
            threshold=threshold,
            sentence="The genome-doubling call could not be cross-checked. " + limit,
            source=spec.source,
            reason="input has no allele-specific copy number",
        )
    total = sum(s.length for s in known)
    zero = sum(
        s.length for s in known if round(s.major_cn or 0) == 0 or round(s.minor_cn or 0) == 0
    )
    odd_even = sum(
        s.length for s in known if round(s.major_cn or 0) % 2 != round(s.minor_cn or 0) % 2
    )
    zero_share = zero / total
    odd_even_share = odd_even / total
    purple = _purple_says_doubled(known, t)
    modal = _modal_major_cn(known) >= 2

    problems: list[str] = []
    if wgd_call is True:
        if zero_share <= t["zero_allele_fraction"]:
            problems.append(
                f"only {zero_share:.1%} of the genome has an allele at 0, so the doubling may "
                "be a quiet profile read as doubled"
            )
        if odd_even_share <= t["odd_even_fraction"]:
            problems.append(
                f"only {odd_even_share:.1%} of the genome has one odd and one even allele, so "
                "an even-only profile may have been called doubled"
            )
    votes = {
        "Onca": wgd_call,
        "a count of chromosomes with extra copies": purple,
        "the most common copy state": modal,
    }
    cast = {k: v for k, v in votes.items() if v is not None}
    if len(set(cast.values())) > 1:
        said = ", ".join(f"{k} says {'doubled' if v else 'not doubled'}" for k, v in cast.items())
        problems.append(f"the doubling rules disagree: {said}")
    if problems:
        sentence = "The doubling call is ambiguous: " + "; ".join(problems) + ". " + limit
    else:
        sentence = "The doubling call is consistent across the rules checked. " + limit
    return QCCheck(
        id="doubling_ambiguity",
        title=spec.title,
        status="warning" if problems else "passed",
        value=round(zero_share, 4),
        value_kind="fraction",
        threshold=threshold,
        sentence=sentence,
        source=spec.source,
        measures=[
            QCMeasure(id="odd_even", name=DOUBLING_ODD_EVEN_NAME, value=round(odd_even_share, 4))
        ],
    )


def _no_autosomes(spec: QCCheckSpec, check_id: str) -> QCCheck:
    return QCCheck(
        id=check_id,
        title=spec.title,
        status="not_checked",
        value=None,
        threshold="needs autosomal segments",
        sentence="This check was not run because the profile has no autosomal segments.",
        source=spec.source,
        reason=NO_AUTOSOMES_REASON,
    )


def assess_quality(profile: TumourProfile, wgd_call: bool | None) -> QCVerdict:
    """Run the input-quality checks on a profile and roll them up into a verdict."""
    reg = load_qc_registry()
    if any(s.chromosome in AUTOSOMES for s in profile.segments):
        checks = [
            _impossible_fit(profile, reg.checks["impossible_fit"]),
            _noisy_profile(profile, reg.checks["noisy_profile"]),
            _doubling_ambiguity(profile, reg.checks["doubling_ambiguity"], wgd_call),
            _low_purity(profile, reg.checks["low_purity"]),
            _near_normal(profile, reg.checks["near_normal"]),
        ]
    else:
        checks = [
            _no_autosomes(reg.checks[i], i)
            for i in ("impossible_fit", "noisy_profile", "doubling_ambiguity")
        ]
        checks += [
            _low_purity(profile, reg.checks["low_purity"]),
            _no_autosomes(reg.checks["near_normal"], "near_normal"),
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


QUALITY_NOT_RUN_TEXT = "quality checks not run"

_NOISY_TOOLS = frozenset({"ploidy", "aneuploidy", "wgii", "cin_signatures"})
_DOUBLING_TOOLS = frozenset({"ploidy", "aneuploidy"})


def _is_deep_deletion(finding: Finding) -> bool:
    return finding.call == "deep_deletion" and finding.id.partition(":")[0] in ("gene", "region")


def _is_gene_not_deleted(finding: Finding) -> bool:
    """A measured gene finding that is not a deep deletion: a "nothing found" statement."""
    return (
        finding.id.partition(":")[0] == "gene"
        and finding.status == "ok"
        and finding.call in ("neutral", "gain", "loss", "amplification")
    )


def purity_note_lines(verdict: QCVerdict | None) -> list[str]:
    """The purity note as its own line, when it is set but no warning already carries it."""
    if verdict is None or not verdict.deep_deletion_purity_note:
        return []
    if any(c.id == "low_purity" and c.status in ("warning", "failed") for c in verdict.checks):
        return []
    return [DEEP_DELETION_NOTE]


def finding_warnings(verdict: QCVerdict | None, finding: Finding) -> list[str]:
    """Plain-English input-quality warnings for one finding: one sentence per check that did
    not pass and bears on it, without duplicates. No verdict (an older analysis) gives none."""
    if verdict is None:
        return []
    status = {c.id: c.status for c in verdict.checks}
    sentences = {c.id: c.sentence for c in verdict.checks}
    out: list[str] = []

    def add(text: str) -> None:
        if text not in out:
            out.append(text)

    if status.get("impossible_fit") == "failed":
        add(
            "The copy-number profile has an impossible fit, so this result may not be "
            "reliable: " + sentences["impossible_fit"]
        )
    noisy = status.get("noisy_profile") in ("warning", "failed")
    if noisy and (
        finding.tool in _NOISY_TOOLS
        or finding.id.startswith("region:")
        or _is_deep_deletion(finding)
    ):
        add(
            "The profile looks noisy because of its homozygous deletions, so this result may "
            "be inflated by artefacts: " + sentences["noisy_profile"]
        )
    if status.get("doubling_ambiguity") == "warning" and (
        finding.id == "wgd" or finding.tool in _DOUBLING_TOOLS
    ):
        add(
            "The genome-doubling call is ambiguous, so ploidy-based results may shift with a "
            "different call: " + sentences["doubling_ambiguity"]
        )
    low_purity = status.get("low_purity") == "warning" or verdict.deep_deletion_purity_note
    if low_purity and _is_deep_deletion(finding):
        add("Tumour purity is low, so deep deletions may be missed or under-called at this purity.")
    elif low_purity and _is_gene_not_deleted(finding):
        add("A deep deletion here could be missed at this purity.")
    if status.get("near_normal") == "warning":
        add(
            "The profile is near normal; the absence of changes is not informative for "
            "this profile."
        )
    return out


DRAFT_NOTE = "draft thresholds, awaiting approval"
FAILS_NOTE = "Results are shown but are not reliable for instability or evolution conclusions."
_LEVEL_WORDS = {
    "passes": "passes",
    "passes_with_warnings": "passes with warnings",
    "fails": "fails",
}
_STATUS_WORDS = {
    "passed": "passed",
    "warning": "warning",
    "failed": "failed",
    "not_checked": "not checked",
}


def _first_sentence(text: str) -> str:
    return text.split(". ")[0].rstrip(".")


_LEVEL_ORDER: dict[QCVerdictLevel, int] = {"passes": 0, "passes_with_warnings": 1, "fails": 2}


def worse_verdict(a: QCVerdict | None, b: QCVerdict | None) -> QCVerdictLevel | None:
    """The worse of two input-quality verdicts (fails > passes_with_warnings > passes), or None
    when either tumour has no verdict (its quality checks were not run)."""
    if a is None or b is None:
        return None
    return max(a.verdict, b.verdict, key=_LEVEL_ORDER.__getitem__)


def shown_level(verdict: QCVerdict | None) -> QCVerdictLevel | None:
    """The verdict to show, or None ("not checked") when no check was run: the roll-up ignores
    checks that did not run, so with none run it says "passes"."""
    if verdict is None or (
        verdict.checks and all(c.status == "not_checked" for c in verdict.checks)
    ):
        return None
    return verdict.verdict


def level_word(verdict: QCVerdict | None) -> str:
    level = shown_level(verdict)
    return "not checked" if level is None else _LEVEL_WORDS[level]


def _title_words(c: QCCheck) -> str:
    return f"{c.title[:1].lower()}{c.title[1:]}"


def unchecked_titles(verdict: QCVerdict) -> list[str]:
    """The checks that did not run on this input, named for use inside a sentence."""
    return [_title_words(c) for c in verdict.checks if c.status == "not_checked"]


def verdict_line(verdict: QCVerdict | None) -> str:
    """One plain-English line for the input-quality verdict, for every surface that shows it.
    It names every check that did not run, with the reason (QC spec section 4.1)."""
    if verdict is None:
        return f"Input quality: {QUALITY_NOT_RUN_TEXT}"
    line = f"Input quality: {level_word(verdict)}"
    reasons = [
        f"{_title_words(c)} ({_first_sentence(c.sentence)})"
        for c in verdict.checks
        if c.status in ("warning", "failed")
    ]
    if reasons:
        line += " — " + "; ".join(reasons)
    line += "."
    if verdict.verdict == "fails":
        line += " " + FAILS_NOTE
    unchecked = [
        _title_words(c) + (f" ({c.reason})" if c.reason else "")
        for c in verdict.checks
        if c.status == "not_checked"
    ]
    if unchecked:
        line += " Not checked: " + "; ".join(unchecked) + "."
    if not verdict.thresholds_approved:
        line += f" ({DRAFT_NOTE})"
    return line


def verdict_line_with_limits(verdict: QCVerdict | None) -> str:
    """The verdict line followed by the checks Onca cannot run, so a pass is never read as full
    clearance. For surfaces that do not already append ``not_run_line()``."""
    line = verdict_line(verdict)
    return line if verdict is None else f"{line} {not_run_line()}"


def _cell(text: object) -> str:
    return str(text).replace("|", "/").replace("\n", " ")


def check_table_markdown(verdict: QCVerdict) -> list[str]:
    """A markdown table with one row per check."""
    rows = ["| Check | Status | Value | Threshold | What it means |", "|---|---|---|---|---|"]
    for c in verdict.checks:
        value: object = "n/a" if c.value is None else c.value
        name = check_value_name(c)
        if c.value is not None and (name or c.measures):
            parts = [f"{name}: {c.value}" if name else str(c.value)]
            value = "; ".join([*parts, *(f"{m.name}: {m.value}" for m in c.measures)])
        sentence = c.sentence if c.status != "not_checked" or not c.reason else c.reason
        rows.append(
            f"| {_cell(c.title)} | {_STATUS_WORDS[c.status]} | {_cell(value)} | "
            f"{_cell(c.threshold)} | {_cell(sentence)} |"
        )
    return rows


def not_run_line() -> str:
    return "Checks Onca cannot run: " + ", ".join(NOT_RUN) + "."
