"""Display formatting shared by the CLI and the agent layer."""

from __future__ import annotations


def percentile_ordinal(percentile: float) -> str:
    """A percentile rounded to a whole number with its English ordinal suffix ("72nd")."""
    n = int(f"{percentile:.0f}")
    suffix = "th" if 11 <= n % 100 <= 13 else {1: "st", 2: "nd", 3: "rd"}.get(n % 10, "th")
    return f"{n}{suffix}"
