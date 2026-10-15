"""One table of display precision and its basis (evidence-layer spec §4). Full values are kept
in the evidence bundle; displays never claim more precision than the input supports."""

from __future__ import annotations

from decimal import Decimal
from typing import Literal

Kind = Literal[
    "ploidy",
    "copy_number",
    "fraction",
    "purity",
    "wgii",
    "activity",
    "count",
    "bp",
    "megabases",
    "coordinate",
    "flag",
    "text",
]

DECIMALS: dict[Kind, int | None] = {
    "ploidy": 2,
    "copy_number": 2,
    "fraction": 0,  # shown as a whole percentage
    "purity": None,  # as supplied (see display)
    "wgii": 2,
    "activity": 2,
    "count": 0,
    "bp": 0,
    "megabases": 1,
    "coordinate": 0,
    "flag": None,
    "text": None,
}

_BASIS: dict[Kind, str] = {
    "ploidy": "2 decimals: a length-weighted mean of segment copy numbers (or the caller's value)",
    "copy_number": "2 decimals: a length-weighted mean of segment copy numbers",
    "fraction": "whole percent: a share of the genome measured from segment lengths",
    "purity": "as supplied by the copy-number caller or the user",
    "wgii": "2 decimals: an average of per-chromosome altered fractions",
    "activity": "2 decimals: signature activities from the Drews et al. method",
    "count": "integer count",
    "bp": "integer base pairs",
    "megabases": "1 decimal: total length in millions of base pairs",
    "coordinate": "exact base-pair coordinate",
    "flag": "yes or no",
    "text": "category",
}


def basis(kind: Kind) -> str:
    return _BASIS[kind]


def _supplied_decimals(x: float) -> int:
    exp = Decimal(repr(x)).normalize().as_tuple().exponent
    return max(0, -exp) if isinstance(exp, int) else 0


def display(kind: Kind, value: object) -> str:
    if value is None:
        return "not available"
    if kind == "flag":
        return "yes" if bool(value) else "no"
    if kind == "text" or isinstance(value, str):
        return str(value)
    x = float(value)  # type: ignore[arg-type]
    if kind == "fraction":
        return f"{100 * x:.0f}%"
    if kind == "purity":
        places = max(0, _supplied_decimals(x) - 2)
        return f"{100 * x:.{places}f}%"
    if kind == "bp":
        return f"{int(x):,} bp"
    if kind == "coordinate":
        return f"{int(x):,}"
    if kind == "megabases":
        return f"{x / 1e6:.1f} Mb"
    if kind == "count":
        return str(int(x))
    decimals = DECIMALS[kind]
    return f"{x:.{decimals}f}"


def kind_of_basis(text: str) -> Kind | None:
    """The kind whose basis is `text` (a finding records its precision basis, not its kind)."""
    return next((k for k, b in _BASIS.items() if b == text), None)


def display_difference(kind: Kind, a: float, b: float) -> str:
    """b - a at the precision `kind` shows its values, signed; a difference that rounds to
    zero is shown unsigned. Purity keeps the decimals supplied for either value."""
    d = b - a
    if kind == "purity":
        d = round(d, max(_supplied_decimals(a), _supplied_decimals(b)))
    shown = display(kind, abs(d))
    if shown == display(kind, 0.0):
        return shown
    return ("+" if d > 0 else "-") + shown
