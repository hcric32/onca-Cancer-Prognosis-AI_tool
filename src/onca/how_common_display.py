"""Words and rows for the comparison with non-doubled TCGA tumours, shared by every surface."""

from __future__ import annotations

from typing import TYPE_CHECKING

from onca.how_common import MIN_TUMOURS, ArmShare, HowCommon
from onca.type_panel import share_with_range
from onca.validation_wording import label_words

if TYPE_CHECKING:
    from onca.results import AnalysisResults

STATUS_KEY = "how_common"
HEADING = "Arm changes compared with non-doubled TCGA"
INTRO = (
    "Copy number alone can't show the order of these changes. The percentages say how many TCGA "
    "tumours have each change. They do not say when it happened, whether it drove this tumour, or "
    "how the tumour will behave."
)
COLUMNS = ("Change", "Average copies", "Share of TCGA tumours with it", "Note")
RULE = (
    "An arm counts as gained or lost here when its average copy number is at least 0.5 above or "
    "below 2. Most of the arm may be unchanged, here and in the TCGA tumours: a small region with "
    "many copies can raise the average. Smaller changes and copy-neutral LOH are not covered."
)
NO_CHANGE = (
    "No arm's average copy number is 0.5 or more above or below 2. Smaller changes and "
    "copy-neutral LOH are not covered here."
)
NOT_RUN = "Not available for analyses saved before this feature; re-run the analysis to see it."
CLI_LINE = "Arm changes compared with non-doubled TCGA tumours: see the analysis page or report."
CALL_NOTES = {
    "neutral": "no change (under 20% gained and under 20% lost)",
    "not_called": "not called (neither gain nor loss covers 80% of the arm)",
}
CALL_WORDS = {"gain": "gain", "loss": "loss", "neutral": "no change", "not_called": "no call"}


def heading(h: HowCommon | None) -> str:
    return f"{HEADING} {h.cancer_type} tumours" if h and h.cancer_type else f"{HEADING} tumours"


def share_text(r: ArmShare) -> str:
    if r.k == 0:
        return f"not seen in {r.n} tumours"
    pct, lo, hi = share_with_range(r.k, r.n)
    return f"{pct:.0f}% ({r.k} of {r.n}; {lo:.0f}-{hi:.0f}%)"


def share_value(r: ArmShare, cancer_type: str | None) -> str:
    """The share as a value for the chat, naming its group: no brackets, because the model often
    adds its own."""
    group = f"{r.n} non-doubled TCGA {cancer_type} tumours"
    if r.k == 0:
        return f"none of {group}"
    pct, lo, hi = share_with_range(r.k, r.n)
    return f"{pct:.0f}%, {r.k} of {group}, 95% range {lo:.0f}-{hi:.0f}%"


def table_rows(h: HowCommon) -> list[dict[str, str]]:
    return [
        {
            "change": f"{r.arm} {r.change}",
            "copies": f"{r.copies:.1f}",
            "share": share_text(r),
            "note": (
                f"Onca's arm call differs: {CALL_NOTES.get(r.onca_call, r.onca_call)}"
                if r.onca_call
                else ""
            ),
        }
        for r in h.rows
    ]


def _arms_left_out(h: HowCommon) -> list[str]:
    out = []
    if h.only_onca_call:
        out.append(
            f"Onca's arm calls also include {', '.join(h.only_onca_call)}: most of the arm is "
            "changed, but its average is within 0.5 of 2 copies."
        )
    if h.not_covered:
        out.append(f"Too little data to say: {', '.join(h.not_covered)}.")
    return out


def notes(h: HowCommon) -> list[str]:
    """What the reader needs to know under the table."""
    out = [
        f"Compared with {h.n} TCGA {h.cancer_type} tumours that Onca calls not doubled (ASCAT copy "
        "number from SNP arrays). Tumours with a borderline doubling call, failing input quality "
        "or a ploidy that does not round to 2 are left out.",
        RULE,
        *_arms_left_out(h),
        f"{h.no_change} of the {h.n} tumours have no arm change by this rule. TCGA types can mix "
        "subtypes with different arm changes.",
        "The ranges are 95% ranges. They reflect the number of tumours only, not errors in copy "
        "number or doubling calls.",
    ]
    if h.absolute_known:
        pct = 100 * h.absolute_doubled / h.absolute_known
        out.append(
            "Doubling calls differ between methods. Of the tumours of this kind that it covers, "
            f"ABSOLUTE calls about {pct:.0f}% doubled; they are still counted. It also calls some "
            "tumours not doubled that Onca calls doubled; they are left out. The percentage is for "
            "all cancer types together."
        )
    out.append(f"These percentages: {label_words(STATUS_KEY)}.")
    return out


def reason(h: HowCommon) -> str:
    """Why there is no table; "" when there is one, or when the tumour is doubled."""
    return {
        "not_called": "Not shown: genome doubling could not be called for this tumour.",
        "not_run": "Not shown: this analysis has no doubling call or no arm calls.",
        "partial": "Not shown: this re-run covers only some chromosomes.",
        "custom": (
            "Not shown: genome doubling or the arms were called with custom settings, but the TCGA "
            "tumours were called with the standard ones."
        ),
        "borderline": "Not shown: this tumour's genome-doubling call is borderline.",
        "qc_failed": "Not shown: this tumour's input quality fails.",
        "ploidy": (
            "Not shown: this tumour's ploidy does not round to 2, so its arm calls count from "
            "another number of copies than this comparison does."
        ),
        "no_type": "Not shown: this needs a TCGA cancer type.",
        "small_type": (
            f"Not shown: TCGA has {h.n} non-doubled {h.cancer_type} tumours that can be compared, "
            f"and at least {MIN_TUMOURS} are needed."
        ),
        "no_arm": "Not shown: no chromosome arm of this tumour has enough data.",
        "no_change": NO_CHANGE,
    }.get(h.status, "")


# The same reasons without their numbers, which the model may not write.
_FOR_MODEL = {
    "ploidy": "Not shown: this tumour's ploidy is too far from the normal copy number.",
    "small_type": "Not shown: TCGA has too few non-doubled tumours of this type.",
    "no_change": "No arm changed enough to count, by its average copy number.",
}


def model_words(h: HowCommon) -> list[str]:
    """The comparison's text for the model: no percentages, which are values it inserts."""
    if h.status == "doubled":
        return []
    if h.status not in ("shown", "no_change"):
        return [f"{heading(h)}: {_FOR_MODEL.get(h.status) or reason(h)}"]
    out = [heading(h)] if h.status == "shown" else [f"{heading(h)}: {_FOR_MODEL['no_change']}"]
    if h.status == "shown":
        out.append(
            "A change here means that the arm's average copy number is above or below the normal "
            "copy number by more than a set cutoff. Most of the arm may be unchanged."
        )
        out.append(
            "Doubling calls differ between methods, so some of the TCGA tumours may be doubled. "
            "Copy-neutral LOH is not covered."
        )
    if differs := [r for r in h.rows if r.onca_call]:
        calls = (
            f"{r.arm} {r.change}: {CALL_WORDS.get(str(r.onca_call), r.onca_call)}" for r in differs
        )
        out.append(f"Onca's own arm call differs for {'; '.join(calls)}.")
    if h.only_onca_call:
        out.append(
            "Called by Onca but not a change by average copy number: "
            f"{', '.join(h.only_onca_call)}."
        )
    if h.not_covered:
        out.append(f"Too little data to say: {', '.join(h.not_covered)}.")
    return out


def saved_or_missing(results: AnalysisResults) -> HowCommon | str | None:
    """The saved comparison; the words for an older analysis; None where it has no place (a
    doubled tumour, or an analysis without an evolution reading)."""
    h = results.how_common
    if h is not None:
        return None if h.status == "doubled" else h
    ev = results.evolution
    return NOT_RUN if ev is not None and ev.status == "no_doubling" else None


def section(h: HowCommon | str | None) -> list[str]:
    if h is None or (isinstance(h, HowCommon) and h.status == "doubled"):
        return []
    if isinstance(h, str):
        return [f"### {heading(None)}", "", h, ""]
    lines = [f"### {heading(h)}", ""]
    if h.status != "shown":
        left_out = _arms_left_out(h) if h.status == "no_change" else []
        return [*lines, " ".join([reason(h), *left_out]), ""]
    lines += [INTRO, "", f"| {' | '.join(COLUMNS)} |", "| --- | --- | --- | --- |"]
    lines += [
        f"| {r['change']} | {r['copies']} | {r['share']} | {r['note'] or '-'} |"
        for r in table_rows(h)
    ]
    lines.append("")
    for note in notes(h):
        lines += [note, ""]
    return lines


def markdown(results: AnalysisResults) -> list[str]:
    """The report subsection, after the evolution path; [] where it has no place."""
    return section(saved_or_missing(results))


def page_view(results: AnalysisResults) -> dict[str, object] | None:
    h = saved_or_missing(results)
    if h is None:
        return None
    if isinstance(h, str):
        return {"heading": heading(None), "text": h, "rows": [], "notes": []}
    shown = h.status == "shown"
    left_out = _arms_left_out(h) if h.status == "no_change" else []
    return {
        "heading": heading(h),
        "text": INTRO if shown else reason(h),
        "columns": COLUMNS,
        "rows": table_rows(h) if shown else [],
        "notes": notes(h) if shown else left_out,
    }
