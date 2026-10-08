"""Plain-text explanation of one finding, read from the local evidence bundle (spec §6).

Local only: this module reads the bundle and formats it. It never builds a model request.
"""

from __future__ import annotations

from typing import Any

from onca.evidence.model import EvidenceBundle, Finding, Pointer, param_text
from onca.params import PARAMS
from onca.precision import Kind, display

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


def _margin_kind(units: str | None) -> Kind:
    return "copy_number" if units == "copies" else "fraction"


def _margin_text(value: float, units: str | None, *, signed: bool) -> str:
    sign = "+" if signed else ""
    if units == "copies":
        return f"{value:{sign}.2f} copies"
    return f"{100 * value:{sign}.1f} points"


def _validation_word(f: Finding) -> str:
    v = f.validation
    if v.note:
        return "custom parameters, outside validated settings"
    if not v.validated:
        return "not validated"
    return "validated, see caveat" if v.caveat else "validated"


def _sensitivity_text(f: Finding) -> str:
    s = f.sensitivity
    if s.status == "holds":
        text = f"holds across {len(s.tested)} checks"
    elif s.status == "changes":
        text = f"changes at: {', '.join(s.changed_at)}"
    else:
        return f"not checked: {s.note or 'no reason recorded'}"
    return f"{text} ({s.note})" if s.note else text


def _pointer_text(p: Pointer) -> str:
    if p.keys:
        shown = ", ".join(p.keys[:_MAX_KEYS])
        extra = len(p.keys) - _MAX_KEYS
        more = f", and {extra} more" if extra > 0 else ""
        return f"{p.table}.csv rows {shown}{more}"
    if p.filter:
        return f"{p.table}.csv where {p.filter}"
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


def _row(f: Finding, bundle: EvidenceBundle, table: str) -> dict[str, Any] | None:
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
        row = _row(f, bundle, "arms")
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
    row = _row(f, bundle, "genes")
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
    lines = [f"{_headline(f.title, f.display)}  ({_validation_word(f)})"]
    if f.status != "ok":
        lines.append(f"Status: {f.status} — {f.reason or 'no reason recorded'}")
    else:
        if f.rule:
            lines.append(f"Rule: {f.rule}")
        lines.append(_measured_line(f, bundle))
        deciding = _deciding_line(f, bundle)
        if deciding:
            lines.append(deciding)
        if f.margin is not None and f.threshold is not None:
            kind = _margin_kind(f.margin_units)
            line = (
                f"Margin: {_margin_text(f.margin, f.margin_units, signed=True)} "
                f"from the cutoff {display(kind, f.threshold)}"
            )
            if f.borderline is not None and f.borderline_margin is not None:
                within = _margin_text(f.borderline_margin, f.margin_units, signed=False)
                meaning = f"borderline means within {within} of the cutoff"
                line += (
                    f" (borderline; {meaning})" if f.borderline else f" (not borderline; {meaning})"
                )
            lines.append(line)
        lines.append(f"Sensitivity: {_sensitivity_text(f)}")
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
    return NL.join(lines)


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
