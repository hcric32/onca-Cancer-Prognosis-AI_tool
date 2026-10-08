"""Plain-text explanation of one finding, read from the local evidence bundle (spec §6).

Local only: this module reads the bundle and formats it. It never builds a model request.
"""

from __future__ import annotations

from onca.evidence.model import EvidenceBundle, Finding, Pointer, param_text
from onca.params import PARAMS
from onca.precision import Kind, display

_MAX_KEYS = 10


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


def format_finding(f: Finding, bundle: EvidenceBundle) -> str:
    """The evidence behind one finding as plain lines; omits lines that do not apply."""
    del bundle  # the finding carries its own pointers; kept for a uniform formatter signature
    head = f"{f.title}: {f.display}" if f.display else f.title
    lines = [f"{head}  ({_validation_word(f)})"]
    if f.status != "ok":
        lines.append(f"Status: {f.status} — {f.reason or 'no reason recorded'}")
    else:
        if f.rule:
            lines.append(f"Rule: {f.rule}")
        lines.append(
            f"Measured: {f.display} (full value {f.value!r}; "
            f"{f.display_precision}: {f.precision_basis})"
        )
        if f.margin is not None and f.threshold is not None:
            kind = _margin_kind(f.margin_units)
            line = (
                f"Margin: {_margin_text(f.margin, f.margin_units, signed=True)} "
                f"from the cutoff {display(kind, f.threshold)}"
            )
            if f.borderline is not None and f.borderline_margin is not None:
                within = _margin_text(f.borderline_margin, f.margin_units, signed=False)
                line += f" (borderline: {'yes' if f.borderline else 'no'}, within {within})"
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
    return "\n".join(lines)


def format_list(bundle: EvidenceBundle) -> str:
    """One line per finding: its id (what to ask for), title and result."""
    if not bundle.findings:
        return "This analysis has no findings."
    width = max(len(f.id) for f in bundle.findings)
    out = []
    for f in bundle.findings:
        result = f.display if f.status == "ok" and f.display else f.status
        out.append(f"{f.id:<{width}}  {f.title}: {result}")
    return "\n".join(out)
