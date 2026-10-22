"""Display formatting shared by the CLI and the agent layer."""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from onca.results import ReferenceComparison


def percentile_ordinal(percentile: float) -> str:
    """A percentile rounded to a whole number with its English ordinal suffix ("72nd")."""
    n = int(f"{percentile:.0f}")
    suffix = "th" if 11 <= n % 100 <= 13 else {1: "st", 2: "nd", 3: "rd"}.get(n % 10, "th")
    return f"{n}{suffix}"


def reference_line(c: ReferenceComparison, caveat_note: str) -> str:
    """One reference percentile line; ``caveat_note`` (e.g. " (see caveat above)") is added only
    when the comparison carries a caveat. Shared by the CLI and the browser page."""
    return (
        f"{c.feature} = {c.value:g}: {percentile_ordinal(c.percentile)} percentile of "
        f"{c.cancer_type} (n={c.cohort_size})"
        + ("" if c.validated else " (unvalidated)")
        + (caveat_note if c.caveat else "")
    )


PERCENT_SCALE = 100.0


def purity_problem(purity: float | None) -> str | None:
    """Why a purity value is unusable (with a hint for percentages), or None when it is fine."""
    if purity is None or 0 < purity <= 1:
        return None
    message = "purity is a fraction between 0 and 1"
    if 1 < purity <= PERCENT_SCALE:
        return message + f"; did you mean {purity / PERCENT_SCALE:g}?"
    return message + f" (got {purity:g})."
