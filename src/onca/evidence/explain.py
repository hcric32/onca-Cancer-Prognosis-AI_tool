"""Plain-text explanation of one finding, read from the local evidence bundle (spec §6).

Local only: this module reads the bundle and formats it. It never builds a model request.
"""

from __future__ import annotations

import re
from typing import Any

from onca import validation_status
from onca.evidence.build import live_failed_checks
from onca.evidence.model import EvidenceBundle, Finding, Pointer, param_text
from onca.params import PARAMS
from onca.precision import Kind, display
from onca.validation_wording import (
    PREDATES_LABELS,
    SUPPLIED,
    join_labels,
    short_label,
    supported,
)

_MAX_KEYS = 10
NL = chr(10)


def resolve_finding_id(words: list[str]) -> str:
    """Map what a biologist types (`arm 17p`, `gene ccnd1`, `cin 3`, `CX3`) to a finding id."""
    if not words:
        return ""
    first = words[0].lower()
    if len(words) == 1:
        if first == "wgd":
            return "wgd"
        if first.startswith("cx") and first[2:].isdigit():
            return f"cin:CX{first[2:]}"
    if len(words) == 2:
        if first == "arm":
            return f"arm:{words[1].lower()}"
        if first == "gene":
            return f"gene:{words[1].upper()}"
        if first == "region":
            return f"region:{words[1]}"
        if first == "cin":
            number = words[1].upper().removeprefix("CX")
            if number.isdigit():
                return f"cin:CX{number}"
    return ":".join(words)


def margin_kind(units: str | None) -> Kind:
    return "copy_number" if units == "copies" else "fraction"


def margin_text(value: float, units: str | None, *, signed: bool) -> str:
    """A margin in copies (2 decimals) or percentage points (1 decimal). A margin that rounds to
    zero is shown as zero, never "-0.0"."""
    sign = "+" if signed else ""
    copies = units == "copies"
    shown, decimals = (value, 2) if copies else (100 * value, 1)
    if round(shown, decimals) == 0:
        shown = 0.0
    return f"{shown:{sign}.{decimals}f} {'copies' if copies else 'points'}"


# Biologist-facing names for the parameters a sensitivity check nudges (sensitivity labels are
# "<parameter key> <value>"); one place, used by the report's Evidence lines.
PARAM_NAMES: dict[str, str] = {
    "arm.gain_offset": "arm gain offset",
    "arm.loss_offset": "arm loss offset",
    "arm.altered_fraction": "arm altered-fraction cutoff",
    "arm.neutral_fraction": "arm neutral-fraction cutoff",
    "arm.min_coverage": "arm minimum coverage",
    "arm.borderline": "arm borderline margin",
    "gene.gain_offset": "gene gain offset",
    "gene.loss_offset": "gene loss offset",
    "gene.deep_deletion_cn": "deep-deletion copy-number cutoff",
    "gene.amp_ploidy_factor": "amplification ploidy factor",
    "gene.borderline": "gene borderline margin",
    "region.max_gap": "largest unmeasured gap bridged within a region",
    "wgd.fraction": "WGD genome-fraction cutoff",
    "wgd.counted_major_cn": "WGD major-allele copy-number cutoff",
    "wgd.borderline": "WGD borderline margin",
}


def readable_point(label: str) -> str:
    """A sensitivity grid label with its parameter key named for a biologist:
    "wgd.fraction 45%" -> "WGD genome-fraction cutoff 45%"; "ploidy 2.39" is unchanged."""
    key, sep, rest = label.partition(" ")
    return f"{PARAM_NAMES[key]}{sep}{rest}" if key in PARAM_NAMES else label


def validation_word(f: Finding) -> str:
    """The finding's two labels in words, or the old status for an analysis saved before them."""
    v = f.validation
    if v.calculated_correctly is not None and v.independent_evidence is not None:
        return join_labels(v.calculated_correctly, v.independent_evidence)
    if v.input == "supplied":
        return SUPPLIED
    if v.note == validation_status.SEX_CHROMOSOME_REGION_NOTE:
        return f"not validated: {v.note}"
    if v.note:
        return "custom parameters, outside validated settings"
    if not v.validated:
        return "not validated"
    return "validated, see caveat" if v.caveat else "validated"


def saved_label(f: Finding) -> str:
    """The finding's two labels, or that its value was supplied; "" for an analysis saved before
    the labels, whose own status still applies."""
    v = f.validation
    is_new = v.calculated_correctly is not None and v.independent_evidence is not None
    return validation_word(f) if is_new or v.input == "supplied" else ""


def has_labels(bundle: EvidenceBundle) -> bool:
    """Whether an analysis was saved with the two labels. A supplied value has none either way."""
    return any(f.validation.calculated_correctly is not None for f in bundle.findings)


def predates_labels(f: Finding) -> bool:
    """Whether a finding should carry the two labels but was saved before they existed."""
    v = f.validation
    applies = f.status == "ok" and v.input != "supplied" and v.method != "not_applicable"
    return applies and v.calculated_correctly is None


def status_text(f: Finding) -> str:
    """The finding's status in the parts that say something, joined with " · ": its two labels
    (the old "validated method" wording for an analysis saved before them), or that the value was
    supplied; then the known-biology checks."""
    v = f.validation
    parts: list[str] = []
    if v.input == "supplied":
        parts.append(SUPPLIED)
    elif v.calculated_correctly is not None and v.independent_evidence is not None:
        words = join_labels(v.calculated_correctly, v.independent_evidence)
        parts.append(f"{words}; see caveat" if v.caveat else words)
    elif v.method == "validated":
        parts.append("validated method, see caveat" if v.caveat else "validated method")
    elif v.method == "not_validated":
        why = f" ({v.method_reason})" if v.method_reason else ""
        parts.append(f"not validated method{why}")
    if v.failed_checks:
        parts.append(f"biology checks failed: {'; '.join(v.failed_checks)}")
    elif v.biology_total > 0:
        parts.append(f"biology checks {v.biology_passed} of {v.biology_total} passed")
    return " · ".join(parts)


def _not_applicable_text(f: Finding) -> str:
    """ "; does not depend on ploidy" naming each parameter whose points cannot change the call
    (they are not counted as checks)."""
    names: list[str] = []
    for label in f.sensitivity.not_applicable:
        key = label.partition(" ")[0]
        name = PARAM_NAMES.get(key, key)
        if name not in names:
            names.append(name)
    return f"; does not depend on {', '.join(names)}" if names else ""


def _not_informative_note(f: Finding) -> str | None:
    """Why the ploidy points could not change the call, from the finding's baseline range (so a
    bundle saved before the odd-baseline wording reads correctly), else the stored note."""
    if f.baseline_range is not None and f.sensitivity.not_informative:
        return f.baseline_range.stays_text()
    return f.sensitivity.not_informative_note


def _sensitivity_text(f: Finding) -> str:
    s = f.sensitivity
    if s.status == "holds":
        text = f"holds across {len(s.tested)} checks"
    elif s.status == "changes":
        text = f"changes at: {', '.join(s.changed_at)}"
    elif s.status == "not_informative":
        return f"ploidy test not informative ({_not_informative_note(f)}){_not_applicable_text(f)}"
    else:
        return f"not checked: {s.note or 'no reason recorded'}{_not_applicable_text(f)}"
    text = f"{text} ({s.note})" if s.note else text
    if s.not_informative:
        points = ", ".join(s.not_informative)
        text = f"{text}; ploidy test not informative at {points} ({_not_informative_note(f)})"
    return text + _not_applicable_text(f)


def _pointer_text(p: Pointer) -> str:
    if p.keys:
        shown = ", ".join(p.keys[:_MAX_KEYS])
        extra = len(p.keys) - _MAX_KEYS
        more = f", and {extra} more" if extra > 0 else ""
        return f"{p.table}.csv rows {shown}{more}"
    if p.filter:
        return f"{p.table}.csv ({p.filter})"
    return f"{p.table}.csv"


def _parameter_text(f: Finding) -> str:
    parts = []
    for key, value in f.source.params.items():
        if key in PARAMS:
            standard = param_text(key, PARAMS[key].default)
            parts.append(f"{key} = {param_text(key, value)} (standard {standard})")
        else:
            parts.append(f"{key} = {value:g}")
    return "; ".join(parts)


def _plain(text: str) -> str:
    return text.replace("_", " ").strip().lower()


def _headline(title: str, result: str) -> str:
    """`title: result`, unless the title already names the result."""
    if not result or _plain(result) in _plain(title):
        return title
    return f"{title}: {result}"


def finding_row(f: Finding, bundle: EvidenceBundle, table: str) -> dict[str, Any] | None:
    """The row of `table` this finding points at (rows read from disk hold strings)."""
    for p in f.evidence:
        if p.table == table and p.keys:
            for row in bundle.tables.get(p.table, []):
                if str(row.get(p.key_column)) == p.keys[0]:
                    return row
    return None


def _fraction(row: dict[str, Any], column: str) -> str | None:
    try:
        return display("fraction", float(row[column]))
    except (KeyError, TypeError, ValueError):
        return None


def _precision_text(f: Finding) -> str:
    """How the value is shown, naming the precision once (the basis often starts with it)."""
    label, basis = f.display_precision, f.precision_basis
    if not label or basis.lower().startswith(label.lower()):
        return basis or label
    return f"{label}: {basis}"


def _measured_line(f: Finding, bundle: EvidenceBundle) -> str:
    if f.value is None:
        why = f.reason or f.rule
        return f"Measured: not measured{': ' + why if why else ''}"
    if f.display_precision == "category":
        row = finding_row(f, bundle, "arms")
        parts = row and [
            _fraction(row, "gained_fraction"),
            _fraction(row, "lost_fraction"),
            _fraction(row, "covered_fraction"),
        ]
        if parts and all(parts):
            gained, lost, covered = parts
            return f"Measured: {gained} of the arm gained, {lost} lost, {covered} covered"
        return f"Measured: {f.display}"
    return f"Measured: {f.display} (full value {f.value!r}; shown as {_precision_text(f)})"


def _deciding_line(f: Finding, bundle: EvidenceBundle) -> str | None:
    """Genes called from their lowest overlapping copy number, not the mean shown as Measured."""
    if f.call not in ("amplification", "deep_deletion"):
        return None
    row = finding_row(f, bundle, "genes")
    try:
        lowest = display("copy_number", float(row["min_cn"])) if row else None
    except (KeyError, TypeError, ValueError):
        lowest = None
    if lowest is None:
        return None
    call = f.call.replace("_", " ")
    return f"Deciding value: lowest overlapping copy number {lowest} ({call} uses the lowest)"


def format_finding(f: Finding, bundle: EvidenceBundle) -> str:
    """The evidence behind one finding as plain lines; omits lines that do not apply."""
    lines = [_headline(f.title, f.display)]
    if f.status != "ok":  # no result, so nothing to call validated
        lines.append(f"Status: {f.status} — {f.reason or 'no reason recorded'}")
    else:
        lines[0] += f"  ({status_text(f)})"
        if f.rule:
            lines.append(f"Rule: {f.rule}")
        lines.append(_measured_line(f, bundle))
        deciding = _deciding_line(f, bundle)
        if deciding:
            lines.append(deciding)
        if f.margin is not None and f.threshold is not None:
            kind = margin_kind(f.margin_units)
            line = (
                f"Margin: {margin_text(f.margin, f.margin_units, signed=True)} "
                f"from the cutoff {display(kind, f.threshold)}"
            )
            if f.borderline is not None and f.borderline_margin is not None:
                within = margin_text(f.borderline_margin, f.margin_units, signed=False)
                meaning = f"borderline means within {within} of the cutoff"
                line += (
                    f" (borderline; {meaning})" if f.borderline else f" (not borderline; {meaning})"
                )
            lines.append(line)
        lines.append(f"Sensitivity: {_sensitivity_text(f)}")
    if f.status == "ok":  # a skipped, failed or withheld finding has no evidence rows
        for pointer in f.evidence:
            lines.append(f"Evidence: {_pointer_text(pointer)}")
    src = f.source
    lines.append(
        f"Source: {', '.join(src.input_columns)}; {f.tool} {f.tool_version}; {src.citation}"
    )
    if src.params:
        lines.append(f"Parameters: {_parameter_text(f)}")
    notes = [t for t in (f.validation.caveat, f.validation.note) if t]
    if notes:
        lines.append(f"Validation: {' '.join(notes)}")
    if predates_labels(f):
        lines.append(PREDATES_LABELS)
    if failed := live_failed_checks(f, bundle):
        lines.append(f"Failed known-biology checks: {'; '.join(failed)}")
    lines += [f"Input quality warning: {w}" for w in f.qc_warnings]
    return NL.join(lines)


def compact_measured(f: Finding, bundle: EvidenceBundle) -> str | None:
    """What was measured, in a few words: the deciding arm fraction for arms, the peak copy
    number and genes for regions, the doubled fraction for WGD, the activity for CIN signatures;
    None when the headline's value says enough."""
    if f.id.startswith("arm:") and f.call in ("gain", "loss"):
        row = finding_row(f, bundle, "arms")
        column = "gained_fraction" if f.call == "gain" else "lost_fraction"
        share = _fraction(row, column) if row else None
        word = "gained" if f.call == "gain" else "lost"
        return f"{share} of the arm {word}" if share else None
    if f.id.startswith("region:"):
        row = finding_row(f, bundle, "regions")
        genes = row.get("genes") if row else None
        names = genes.split(";") if isinstance(genes, str) else list(genes or [])
        peak = "highest" if f.call == "amplification" else "lowest"
        text = f"{peak} copy number {f.display}"
        return f"{text}; genes: {', '.join(names)}" if any(names) else f"{text}; no panel genes"
    if f.id == "wgd":
        return f"{f.display} of the autosomal genome doubled"
    if f.id.startswith("cin:"):
        return f"activity {f.display}"
    return None


def compact_sensitivity(f: Finding) -> str:
    s = f.sensitivity
    if s.status == "holds":
        text = "holds under sensitivity"
    elif s.status == "changes":
        points = ", ".join(readable_point(p) for p in s.changed_at)
        text = f"changes under sensitivity at: {points}"
    elif s.status == "not_informative":
        return f"ploidy test not informative ({_not_informative_note(f)})"
    else:
        return f"sensitivity not checked: {s.note or 'no reason recorded'}"
    text = f"{text} ({s.note})" if s.note else text
    if s.not_informative:
        ploidy = [p for p in s.tested if p.startswith("ploidy ")]
        where = ""
        if any(p not in s.not_informative for p in ploidy):
            # only some ploidy points could not change the call: name them
            where = f" at {', '.join(s.not_informative)}"
        lead = f"ploidy test not informative{where} ({_not_informative_note(f)})"
        others = [p for p in s.tested if p not in s.not_informative]
        if s.status == "holds" and others:
            return f"{lead}; holds at {', '.join(readable_point(p) for p in others)}"
        if s.status == "holds":
            return f"{lead}; {text}"
    return text


def _evidence_table(f: Finding) -> str:
    """The table that holds the rows behind a finding: its first summary table (arms, genes,
    regions), else segments, the input every finding is computed from."""
    return next((p.table for p in f.evidence if p.table != "segments"), "segments")


def format_compact(f: Finding, bundle: EvidenceBundle) -> str:
    """One line for a finding in the report's Evidence section, ending with its evidence file.
    E.g. "Arm 8q: gain — 92% of the arm gained (cutoff 80%, margin +12.0 points); holds under
    sensitivity (evidence/arms.csv)"."""
    if f.status != "ok":
        # A refusal sentence never carries a validation label, and points at no file: a
        # skipped, failed or withheld finding has no evidence rows.
        return f"{f.title}: {f.status} — {f.reason or 'no reason recorded'}"
    source = f"(evidence/{_evidence_table(f)}.csv)"
    word = validation_word(f)
    flag = "" if supported(word) else f" ({short_label(word)})"
    measured = compact_measured(f, bundle)
    if measured:
        call = (f.call or "").replace("_", " ")
        named = not call or re.search(rf"\b{re.escape(call)}\b", f.title, re.I)
        line = f"{f.title if named else f'{f.title}: {call}'} — {measured}"
    else:
        line = _headline(f.title, f.call or f.display)
    if f.margin is not None and f.threshold is not None:
        kind = margin_kind(f.margin_units)
        margin = margin_text(f.margin, f.margin_units, signed=True)
        borderline = ", borderline" if f.borderline else ""
        line += f" (cutoff {display(kind, f.threshold)}, margin {margin}{borderline})"
    return f"{line}{flag}; {compact_sensitivity(f)} {source}"


def format_list(bundle: EvidenceBundle) -> str:
    """One line per finding: its id (what to ask for), title and result."""
    if not bundle.findings:
        return "This analysis has no findings."
    width = max(len(f.id) for f in bundle.findings)
    out = []
    for f in bundle.findings:
        result = f.display if f.status == "ok" else f.status
        out.append(f"{f.id:<{width}}  {_headline(f.title, result)}")
    return NL.join(out)


# The private name is kept for existing callers (tests/evidence/test_explain.py).
_margin_text = margin_text
