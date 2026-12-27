"""Which tools' methods have passed their pre-registered validation (M1a+ spec §5)."""

from __future__ import annotations

import json
from collections.abc import Collection, Iterable, Sequence
from functools import cache
from importlib.resources import files
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict

from onca.known_biology import CheckOutcome, load_checks
from onca.tools.base import INPUT_OUTSIDE_VALIDATION, ToolResult, ToolStatus

NOT_VALIDATED_NOTE = (
    " This method has not yet passed its pre-registered validation "
    "(see docs/validation/concordance-thresholds.md)."
)
OUTSIDE_VALIDATED_INPUT_NOTE = (
    " The method's passed checks do not cover this result, because of the kind of input "
    "(see the caveat and docs/validation/concordance-thresholds.md)."
)
# As saved by analyses made before the label split (2026-12-27).
OLD_OUTSIDE_VALIDATED_INPUT_NOTE = (
    " This result is not validated: the input is outside what the method was validated on "
    "(see the caveat and docs/validation/concordance-thresholds.md)."
)
CUSTOM_PARAMS_NOTE = (
    " This result used custom parameters (see the methods), which no check covers; reference "
    "percentiles are withheld for it."
)
FAILED_CHECK_NOTE = (
    " This result failed a known-biology check (see docs/validation/known-biology-checks.md)."
)


CheckKind = Literal["caller", "independent_reference"]
# What a check tests (label split, 2026-12-27). "shared_input": the comparison used Onca's own copy
# number or ran Onca's own rule on both sides, so it supports neither label. "expected_pattern": the
# answers were tested for a pattern known biology predicts, with nothing separate to compare each
# answer with; a failure is shown, a pass never reads as agreement. ``kind`` cannot say this:
# "caller" covers ASCAT, whose copy number Onca starts from, and ABSOLUTE, a separate program.
CheckTests = Literal[
    "calculation", "independent", "different_tumours", "expected_pattern", "shared_input"
]
CalculationLabel = Literal["yes", "no", "not recorded"]
IndependentAnswer = Literal["agrees", "disagrees", "supported in different tumours", "not tested"]


class RecordedCheck(BaseModel):
    """One recorded validation check on a feature (a caller comparison or an
    independent-reference check), transcribed from the concordance log.

    A failed check blocks ``validated`` unless it is superseded, does not count towards
    status, or carries a recorded owner exception."""

    model_config = ConfigDict(extra="forbid")

    id: str
    kind: CheckKind
    statement: str
    status: Literal["passed", "failed", "not checked"]
    statistic: str
    expected: str
    n: int
    run_date: str
    source: str
    counts_toward_status: bool = True
    superseded_by: str | None = None
    superseded_reason: str | None = None
    approval_commit: str | None = None
    owner_exception: str | None = None
    tests: CheckTests | None = None
    source_name: str | None = None  # what Onca was compared with, as a reader sees it


class FeatureStatus(BaseModel):
    """One tool's (key "ploidy") or one feature's (key "ploidy.fraction_genome_altered")
    validation status. Feature keys are optional and take precedence over the tool key for
    that feature's reference comparisons; tool summaries use the tool key.

    ``caveat`` is a mandatory user-visible qualification recorded with an owner decision
    (spec §5 amendment, 2026-10-01); when set it is appended to the tool's summary and
    carried on every reference comparison of the tool's features.

    ``support_limit`` says where the independent support holds, worded to follow "agrees (X), ".
    """

    validated: bool
    evidence: str
    date: str
    caveat: str | None = None
    known_biology: list[CheckOutcome] = []
    checks: list[RecordedCheck] = []
    support_limit: str | None = None


def blocking_checks(entry: FeatureStatus) -> list[RecordedCheck]:
    """Failed recorded checks that count towards status and are neither superseded nor
    covered by an owner exception."""
    return [
        c
        for c in entry.checks
        if c.status == "failed"
        and c.counts_toward_status
        and c.superseded_by is None
        and c.owner_exception is None
    ]


def unchecked_checks(entry: FeatureStatus) -> list[RecordedCheck]:
    """Recorded checks that count towards status, are not superseded, have no owner
    exception, and were "not checked": the feature has not shown it passes them."""
    return [
        c
        for c in entry.checks
        if c.status == "not checked"
        and c.counts_toward_status
        and c.superseded_by is None
        and c.owner_exception is None
    ]


@cache
def _load_default() -> dict[str, FeatureStatus]:
    return _load()


def _load(path: Path | None = None) -> dict[str, FeatureStatus]:
    """Load a status file (default: the packaged one). Strict rule: an entry is never
    ``validated`` while any of its known-biology checks failed, any blocking recorded check
    failed, or any recorded check that counts towards status was not checked."""
    if path is None:
        text = files("onca").joinpath("data", "validation_status.json").read_text()
    else:
        text = path.read_text()
    status = {k: FeatureStatus.model_validate(v) for k, v in json.loads(text).items()}
    for key, entry in status.items():
        if entry.validated and any(o.status == "failed" for o in entry.known_biology):
            raise ValueError(f"{key}: marked validated but a known-biology check failed")
        if entry.validated:
            for check in blocking_checks(entry):
                raise ValueError(f"{key}: marked validated but check {check.id} failed")
            for check in unchecked_checks(entry):
                raise ValueError(f"{key}: marked validated but check {check.id} was not checked")
    return status


def load_validation_status() -> dict[str, FeatureStatus]:
    return _load_default()


def _outcomes(key: str) -> list[CheckOutcome]:
    """Every known-biology outcome stored under ``key`` and under its tool."""
    status = load_validation_status()
    keys = [key] if "." not in key else [key, key.split(".", 1)[0]]
    return [o for k in keys if (e := status.get(k)) is not None for o in e.known_biology]


def failed_checks(
    key: str, *, gene: str | None = None, arm: str | None = None
) -> list[CheckOutcome]:
    """Failed known-biology outcomes stored under ``key`` and under its tool, optionally
    restricted to a gene and/or arm."""
    status = load_validation_status()
    keys = [key] if "." not in key else [key, key.split(".", 1)[0]]
    out: list[CheckOutcome] = []
    for k in keys:
        entry = status.get(k)
        if entry is None:
            continue
        for o in entry.known_biology:
            if o.status != "failed":
                continue
            if gene is not None and o.gene != gene:
                continue
            if arm is not None and o.arm != arm:
                continue
            out.append(o)
    return out


def check_name(outcome: CheckOutcome) -> str:
    """A check's statement with the cancer type it was run on in brackets, when it has one."""
    if outcome.cancer_type:
        return f"{outcome.statement} ({outcome.cancer_type})"
    return outcome.statement


def _tool_keys(tool: str) -> list[str]:
    """The tool's status key and its feature keys ("ploidy", "ploidy.fraction_genome_altered")."""
    return [tool, *(k for k in load_validation_status() if k.startswith(tool + "."))]


def tool_has_failed_check(tool: str) -> bool:
    """Whether any known-biology check on the tool or on one of its features failed."""
    return any(failed_checks(k) for k in _tool_keys(tool))


def finding_failed_checks(
    tool: str,
    *,
    feature: str | None = None,
    genes: Collection[str] = (),
    arm: str | None = None,
) -> list[str]:
    """Names of the failed known-biology checks that apply to one finding of ``tool``: checks
    on the tool, and on ``feature`` (the finding's feature key, e.g.
    "ploidy.fraction_genome_altered") when it has one, that are not scoped to a gene or arm, or
    are scoped to one of ``genes`` or to ``arm``. The tumour's own cancer type does not matter:
    a failure is shown whatever type is analysed, naming the type it failed in."""
    names = [
        check_name(o)
        for o in failed_checks(feature or tool)
        if (o.gene is None or o.gene in genes) and (o.arm is None or o.arm == arm)
    ]
    return list(dict.fromkeys(names))


def finding_check_counts(
    tool: str,
    *,
    feature: str | None = None,
    genes: Collection[str] = (),
    arm: str | None = None,
    also_feature: str | None = None,
) -> tuple[int, int]:
    """(passed, total) known-biology checks recorded for one finding of ``tool``: looked up in
    the same places, with the same gene and arm scoping, as ``finding_failed_checks``;
    "not checked" outcomes are not counted. ``also_feature``: a second feature key to look in
    (a check recorded under both keys counts once)."""
    seen: dict[tuple[str, str | None, str | None, str | None], bool] = {}
    for key in dict.fromkeys([feature or tool, *([also_feature] if also_feature else [])]):
        for o in _outcomes(key):
            if o.status == "not checked":
                continue
            if (o.gene is None or o.gene in genes) and (o.arm is None or o.arm == arm):
                seen[(o.id, o.cancer_type, o.gene, o.arm)] = o.status == "passed"
    return sum(seen.values()), len(seen)


FAILED_CHECKS_CLOSING = "Failed known-biology checks: "


def failed_checks_line(tools: Iterable[str]) -> str | None:
    """Onca's fixed closing line naming every failed known-biology check on the given tools
    (and their features), each with the cancer type it failed in; None when none failed."""
    names = [check_name(o) for t in tools for k in _tool_keys(t) for o in failed_checks(k)]
    unique = list(dict.fromkeys(names))
    return FAILED_CHECKS_CLOSING + "; ".join(unique) + "." if unique else None


def known_biology_lines(tool: str, *, by_call: bool = True) -> list[str]:
    """The known-biology line of the tool and of each of its features that has outcomes; a
    feature's line is prefixed with the feature's name.

    ``by_call=False`` (a gene_cn result made before the split by call type, without
    BY_CALL_FLAG): one combined line over gene_cn and its call keys, in registry order, worded
    exactly as before the split."""
    if tool == "gene_cn" and not by_call:
        status = load_validation_status()
        order = {c.id: i for i, c in enumerate(load_checks())}
        outcomes = sorted(
            (o for k in _tool_keys(tool) if k in status for o in status[k].known_biology),
            key=lambda o: order.get(o.id, len(order)),
        )
        line = _outcomes_line(outcomes)
        return [] if line is None else [line]
    lines: list[str] = []
    for key in _tool_keys(tool):
        line = known_biology_line(key)
        if line is None:
            continue
        feature = key.split(".", 1)[1].replace("_", " ") if "." in key else None
        lines.append(f"{feature}: {line}" if feature else line)
    return lines


def known_biology_line(key: str) -> str | None:
    entry = load_validation_status().get(key)
    return None if entry is None else _outcomes_line(entry.known_biology)


def _outcomes_line(outcomes: list[CheckOutcome]) -> str | None:
    if not outcomes:
        return None
    passed = sum(o.status == "passed" for o in outcomes)
    failed = [o for o in outcomes if o.status == "failed"]
    unchecked = sum(o.status == "not checked" for o in outcomes)
    line = f"Known-biology checks: {passed} of {passed + len(failed)} passed"
    parts = []
    if failed:
        names = "; ".join(check_name(o) for o in failed)
        parts.append(f"{len(failed)} failed: {names}")
    if unchecked:
        parts.append(f"{unchecked} not checked")
    return "; ".join([line, *parts])


def entry_method_validated(entry: FeatureStatus | None) -> bool:
    """Whether the entry's method is validated apart from failed known-biology checks. The
    loader forbids ``validated`` with a failed check, so an entry whose only blocker is a failed
    known-biology check is recorded not validated; it counts here when it has a counted,
    passed recorded check and no blocking or unchecked recorded check."""
    if entry is None:
        return False
    if entry.validated:
        return True
    if not any(o.status == "failed" for o in entry.known_biology):
        return False
    if blocking_checks(entry) or unchecked_checks(entry):
        return False
    return any(
        c.status == "passed" and c.counts_toward_status and c.superseded_by is None
        for c in entry.checks
    )


def tool_method_validated(tool_name: str) -> bool:
    return entry_method_validated(load_validation_status().get(tool_name))


def feature_method_validated(feature: str) -> bool:
    return entry_method_validated(_feature_entry(feature))


def tool_validated(tool_name: str) -> bool:
    entry = load_validation_status().get(tool_name)
    return entry is not None and entry.validated


def _feature_entry(feature: str) -> FeatureStatus | None:
    """The entry for the full feature key (e.g. "ploidy.fraction_genome_altered") if present,
    else the entry for its tool ("ploidy")."""
    status = load_validation_status()
    entry = status.get(feature)
    return entry if entry is not None else status.get(feature.split(".", 1)[0])


def feature_validated(feature: str) -> bool:
    entry = _feature_entry(feature)
    return entry is not None and entry.validated


class IndependentLabel(BaseModel):
    """Whether evidence Onca did not start from agrees with a result, which evidence, and the
    limit on that support (None when there is no support to limit)."""

    model_config = ConfigDict(extra="forbid")

    answer: IndependentAnswer
    sources: list[str]
    limit: str | None = None


def _label_checks(feature: str, *tests: CheckTests) -> list[RecordedCheck]:
    """The feature's checks of these kinds that bear on its labels. An owner exception is not
    looked at: it may keep a status, but it never hides a failed comparison."""
    entry = _feature_entry(feature)
    if entry is None:
        return []
    return [
        c
        for c in entry.checks
        if c.tests in tests
        and c.counts_toward_status
        and c.superseded_by is None
        and c.status != "not checked"
    ]


def calculation_label(feature: str) -> CalculationLabel:
    """ "Calculated correctly": does Onca get the expected value from the same input?"""
    checks = _label_checks(feature, "calculation")
    if not checks:
        return "not recorded"
    return "no" if any(c.status == "failed" for c in checks) else "yes"


def independent_label(feature: str) -> IndependentLabel:
    """ "Independent evidence", with the sources behind the answer, each named once. Any failed
    comparison gives "disagrees"."""

    def named(answer: IndependentAnswer, found: list[RecordedCheck]) -> IndependentLabel:
        names = dict.fromkeys(c.source_name or c.id for c in found)
        entry = _feature_entry(feature)
        supported = answer in ("agrees", "supported in different tumours")
        limit = entry.support_limit if entry is not None and supported else None
        return IndependentLabel(answer=answer, sources=list(names), limit=limit)

    checks = _label_checks(feature, "independent", "different_tumours", "expected_pattern")
    if failed := [c for c in checks if c.status == "failed"]:
        return named("disagrees", failed)
    if agreed := [c for c in checks if c.tests == "independent"]:
        return named("agrees", agreed)
    if supported := [c for c in checks if c.tests == "different_tumours"]:
        return named("supported in different tumours", supported)
    return named("not tested", [])


# Gene copy-number calls are validated by call type (spec §5.2): each gene call reads the
# status of its own key; the gene_cn tool key keeps a mixed (not validated) state.
GENE_CALL_KEYS: dict[str, str] = {
    "amplification": "gene_cn.amplification",
    "deep_deletion": "gene_cn.deep_deletion",
    "gain": "gene_cn.gain_loss",
    "loss": "gene_cn.gain_loss",
    "neutral": "gene_cn.gain_loss",
}
# On every gene_cn result labelled with the call-type split; results made before the split lack
# it and read exactly as they did then.
BY_CALL_FLAG = "gene_validation_by_call"
_CALL_KEY_NAMES = {
    "gene_cn.amplification": "amplification",
    "gene_cn.deep_deletion": "deep-deletion",
    "gene_cn.gain_loss": "gain/loss",
}
# Region findings (focal amplification / deep-deletion regions) have their own keys, judged
# against an independent recount from ABSOLUTE segments rather than GISTIC.
REGION_CALL_KEYS: dict[str, str] = {
    "amplification": "gene_cn.regions.amplification",
    "deep_deletion": "gene_cn.regions.deep_deletion",
}
_REGION_KEY_NAMES = {
    "gene_cn.regions.amplification": "amplification",
    "gene_cn.regions.deep_deletion": "deep-deletion",
}
SEX_CHROMOSOME_REGION_NOTE = "no check covers sex-chromosome regions"
AUTOSOME_NAMES = frozenset(str(i) for i in range(1, 23))
_CONCORDANCE_DOC = "docs/validation/concordance-thresholds.md"


def gene_call_validated(call: str) -> bool:
    """Whether a gene call type (``finding.call`` / the gene's state) is validated."""
    key = GENE_CALL_KEYS.get(call)
    return key is not None and feature_validated(key)


def gene_call_method_validated(call: str) -> bool:
    """Like ``gene_call_validated``, apart from failed known-biology checks."""
    key = GENE_CALL_KEYS.get(call)
    return key is not None and feature_method_validated(key)


def region_call_method_validated(call: str) -> bool:
    key = REGION_CALL_KEYS.get(call)
    return key is not None and feature_method_validated(key)


def gene_call_result_validated(
    qc_flags: Collection[str], call: str, gene: str, *, ignore_failed_checks: bool = False
) -> bool:
    """Whether one gene's call on a gene_cn result is validated: the result was labelled by call
    type, used standard settings on validated input, the call type is validated, and no failed
    known-biology check (on the call's key or on the gene_cn tool) concerns the gene."""
    from onca.analysis import CUSTOM_PARAMS_FLAG  # local: onca.analysis imports this module

    # A failed check on the gene_cn tool key stops the call-type labelling (BY_CALL_FLAG); when
    # the checks are ignored that is not a fault of the method.
    by_call = BY_CALL_FLAG in qc_flags or (ignore_failed_checks and bool(failed_checks("gene_cn")))
    call_validated = (
        gene_call_method_validated(call) if ignore_failed_checks else gene_call_validated(call)
    )
    return (
        by_call
        and CUSTOM_PARAMS_FLAG not in qc_flags
        and INPUT_OUTSIDE_VALIDATION not in qc_flags
        and call_validated
        and (
            ignore_failed_checks
            or not finding_failed_checks("gene_cn", feature=GENE_CALL_KEYS[call], genes=[gene])
        )
    )


def region_result_validated(
    qc_flags: Collection[str],
    call: str,
    chromosome: str,
    genes: Sequence[str],
    *,
    ignore_failed_checks: bool = False,
) -> bool:
    """Whether one region finding of a gene_cn result is validated: an autosomal region, standard
    settings on validated input, its call type's region key is validated, and no failed
    known-biology check on that key concerns any of its genes."""
    from onca.analysis import CUSTOM_PARAMS_FLAG  # local: onca.analysis imports this module

    key = REGION_CALL_KEYS.get(call)
    return (
        key is not None
        and chromosome in AUTOSOME_NAMES
        and CUSTOM_PARAMS_FLAG not in qc_flags
        and INPUT_OUTSIDE_VALIDATION not in qc_flags
        and (feature_method_validated(key) if ignore_failed_checks else feature_validated(key))
        and (ignore_failed_checks or not finding_failed_checks("gene_cn", feature=key, genes=genes))
    )


def _join(names: list[str]) -> str:
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


# Call types as a Limits line names them (gain/loss is two calls to a reader).
_LIMIT_CALL_NAMES = {
    "gene_cn.amplification": ["amplification"],
    "gene_cn.deep_deletion": ["deep-deletion"],
    "gene_cn.gain_loss": ["gain", "loss"],
}


def gene_cn_unchecked_calls() -> list[str]:
    """The gene_cn call types whose method is not validated and that no independent evidence
    disagrees with either: those no check covers. The report names the rest as disagreeing."""
    names = {
        **{k: f"gene {_join(n)} calls" for k, n in _LIMIT_CALL_NAMES.items()},
        **{k: f"{n} region calls" for k, n in _REGION_KEY_NAMES.items()},
    }
    return [
        n
        for k, n in names.items()
        if not feature_method_validated(k) and independent_label(k).answer != "disagrees"
    ]


def gene_cn_call_note() -> str:
    """The gene_cn summary's note on which call types passed their checks, built from the call keys'
    statuses; a validated key's reason is its evidence's lead clause (up to the first "; ")."""
    status = load_validation_status()
    keys = list(_CALL_KEY_NAMES)
    yes = [k for k in keys if (e := status.get(k)) is not None and e.validated]
    no = [k for k in keys if k not in yes]
    parts = [
        f"{_CALL_KEY_NAMES[k].capitalize()} calls passed their check: "
        f"{status[k].evidence.split('; ', 1)[0]}."
        for k in yes
    ]
    parts += _unpassed([(k, f"{_CALL_KEY_NAMES[k]} calls") for k in no])
    parts[-1] = parts[-1][:-1] + f" (see {_CONCORDANCE_DOC})."
    parts.append(_region_note(status))
    return " " + " ".join(parts)


def _unpassed(keys: Sequence[tuple[str, str]]) -> list[str]:
    """Sentences for call types without a passed check, telling a failed one from none."""
    failed = [(k, n) for k, n in keys if independent_label(k).answer == "disagrees"]
    out = []
    for key, name in failed:
        sources = ", ".join(independent_label(key).sources)
        out.append(f"{name[0].upper()}{name[1:]} failed their check against {sources}.")
    if open_ := [n for k, n in keys if (k, n) not in failed]:
        out.append(f"No check covers {_join(open_)}.")
    return out


def _region_note(status: dict[str, FeatureStatus]) -> str:
    yes = [
        n for k, n in _REGION_KEY_NAMES.items() if (e := status.get(k)) is not None and e.validated
    ]
    bits = [f"{_join(yes).capitalize()} regions passed their check."] if yes else []
    bits += _unpassed([(k, f"{n} regions") for k, n in _REGION_KEY_NAMES.items() if n not in yes])
    return " ".join(bits) + (
        " Regions are judged against an independent recount from ABSOLUTE segments; gene calls "
        "against GISTIC."
    )


def tool_caveat(tool_name: str) -> str | None:
    entry = load_validation_status().get(tool_name)
    return entry.caveat if entry is not None else None


def feature_caveat(feature: str) -> str | None:
    entry = _feature_entry(feature)
    return entry.caveat if entry is not None else None


def add_caveat(result: ToolResult, caveat: str) -> ToolResult:
    """Append `` Caveat: <caveat>`` to an OK result's summary (idempotent)."""
    if result.status is not ToolStatus.OK:
        return result
    note = f" Caveat: {caveat}"
    summary = result.summary or ""
    if summary.endswith(note):
        return result
    return result.model_copy(update={"summary": summary + note})


def mark_unvalidated(result: ToolResult, note: str = NOT_VALIDATED_NOTE) -> ToolResult:
    if result.status is not ToolStatus.OK:
        return result
    flags = (
        result.qc_flags
        if "method_not_validated" in result.qc_flags
        else ["method_not_validated", *result.qc_flags]
    )
    summary = result.summary or ""
    if not summary.endswith(note):
        summary += note
    return result.model_copy(update={"qc_flags": flags, "summary": summary})
