"""How a saved SubclonalEvidence is worded on every surface (report, CLI, browser, comparison).

All copy here is fixed by the subclonal evidence plan's Global Constraints; surfaces never
re-word it. Never a clone count, clone list or tree, and no outlook wording."""

from __future__ import annotations

from typing import TYPE_CHECKING, Literal

if TYPE_CHECKING:
    from onca.results import AnalysisResults
    from onca.subclonal.evidence import SubclonalEvidence

SECTION_HEADING = "Subclonal evidence"
REFUSAL_HEADING = "Subclonal evidence: not enough data"
NO_MUTATIONS = "Subclonal evidence: add a mutation file (MAF or VCF) to see this."
NOT_AVAILABLE_OLD = "Subclonal evidence: not available for analyses saved before this feature."
FOOTER = (
    "This shows whether a subclonal population is detectable in one sample. It does not give "
    "the number of clones, and it is not a measure of outlook."
)
# Shown right after the clonal-fraction line wherever it appears (not in chat). The number is
# S1's tuning result (mean signed gap +0.11 to +0.19), hence the credit line (Harry, 2026-12-09).
CLONAL_FRACTION_NOTE = (
    "It tends to read high: in checks on simulated tumours it was about 0.1 above the true value "
    "on average."
)
CREDIT_LINE = "Checked on simulations from Dentro et al. 2021 (CC BY 4.0)."
HISTOGRAM_CAPTION = (
    "Cancer-cell fraction of each SNV (display only, not a validated output). Line at 0.9: clonal."
)

State = Literal["evidence", "no_mutations", "old"]
ANSWER_WORDS = {"yes": "yes", "no": "no", "not_enough_data": "not enough data"}


def state(results: AnalysisResults) -> State:
    """Evidence saved; no mutation file given; or saved before the feature existed (the
    results then carry no ``mutations_given`` at all)."""
    if results.subclonal is not None:
        return "evidence"
    return "old" if results.mutations_given is None else "no_mutations"


def heading(ev: SubclonalEvidence) -> str:
    depth = "-" if ev.nrpcc is None else f"{ev.nrpcc:.0f}"
    return f"{SECTION_HEADING} (from {ev.n_snvs} SNVs; nrpcc {depth})"


def badge(ev: SubclonalEvidence) -> str:
    """The block's badge: the presence answer's status."""
    return "validated" if ev.validated else "not validated"


def clonal_fraction_badge(ev: SubclonalEvidence) -> str:
    """The clonal fraction's own status (S2 validated presence only)."""
    return "validated" if ev.clonal_fraction_validated else "not validated"


def clonal_fraction_label(ev: SubclonalEvidence) -> str:
    """` (not validated)` after the fraction when its status differs from the block's badge;
    otherwise empty, and the block's badge labels it."""
    own = clonal_fraction_badge(ev)
    return "" if own == badge(ev) else f" ({own})"


def clonal_fraction_text(ev: SubclonalEvidence) -> str | None:
    """The fraction as shown, with its spread: `0.62 (±0.15)`."""
    if ev.clonal_fraction is None:
        return None
    spread = "" if ev.uncertainty is None else f" (±{ev.uncertainty:.2f})"
    return f"{ev.clonal_fraction:.2f}{spread}"


def nrpcc_text(ev: SubclonalEvidence) -> str | None:
    return None if ev.nrpcc is None else f"{ev.nrpcc:.0f}"


def clonal_fraction_line(ev: SubclonalEvidence) -> str | None:
    if (text := clonal_fraction_text(ev)) is None:
        return None
    return f"Approximate clonal fraction: {text}{clonal_fraction_label(ev)}"


def clonal_fraction_notes(ev: SubclonalEvidence | None) -> list[str]:
    """The reads-high note and the credit line, when a clonal fraction is shown."""
    if ev is None or clonal_fraction_text(ev) is None:
        return []
    return [CLONAL_FRACTION_NOTE, CREDIT_LINE]


def subclonal_lines(results: AnalysisResults) -> list[str]:
    """The block's lines, in order, exact copy. The heading is the first line."""
    which = state(results)
    if which == "old":
        return [NOT_AVAILABLE_OLD]
    if which == "no_mutations":
        return [NO_MUTATIONS]
    ev = results.subclonal
    assert ev is not None
    if ev.answer == "not_enough_data":
        return [REFUSAL_HEADING, *ev.reasons]
    lines = [heading(ev), f"Evidence of a subclonal population: {ANSWER_WORDS[ev.answer]}"]
    if (cf := clonal_fraction_line(ev)) is not None:
        lines += [cf, *clonal_fraction_notes(ev)]
    return [*lines, FOOTER]


def cli_line(results: AnalysisResults) -> str:
    """The one summary line `onca analyse` prints."""
    which = state(results)
    if which == "old":
        return NOT_AVAILABLE_OLD
    if which == "no_mutations":
        return NO_MUTATIONS
    ev = results.subclonal
    assert ev is not None
    line = f"Subclonal evidence: {ANSWER_WORDS[ev.answer]}"
    if ev.clonal_fraction is not None:
        line += f", clonal fraction ~{ev.clonal_fraction:.2f}"
    return line


def cli_notes(results: AnalysisResults) -> list[str]:
    """Lines `onca analyse` prints after `cli_line` (the note follows the clonal fraction)."""
    return clonal_fraction_notes(results.subclonal)


def subclonal_markdown(results: AnalysisResults) -> str:
    """The report subsection (### heading), placed after the TCGA comparison."""
    lines = subclonal_lines(results)
    ev = results.subclonal
    if ev is None:
        return "\n".join([f"### {SECTION_HEADING}", "", lines[0], ""])
    out = [f"### {lines[0]}", ""]
    if ev.answer == "not_enough_data":
        out += [f"- {r}" for r in ev.reasons]
    else:
        out += [f"- {x}" for x in lines[1:-1]] + [f"- Status: {badge(ev)}", "", lines[-1]]
    return "\n".join([*out, ""])


def analysis_block(results: AnalysisResults) -> dict[str, object]:
    """The browser block's fields (see ui/views.py)."""
    ev = results.subclonal
    which = state(results)
    if ev is None:
        return {"state": which, "lines": subclonal_lines(results)}
    return {
        "state": which,
        "refused": ev.answer == "not_enough_data",
        "heading": REFUSAL_HEADING if ev.answer == "not_enough_data" else heading(ev),
        "badge": badge(ev),
        "answer": f"Evidence of a subclonal population: {ANSWER_WORDS[ev.answer]}",
        "clonal_fraction": clonal_fraction_line(ev) or "",
        "clonal_fraction_notes": clonal_fraction_notes(ev),
        "reasons": list(ev.reasons),
        "footer": FOOTER if ev.answer != "not_enough_data" else "",
        "has_figure": bool(ev.snv_ccfs),
    }
