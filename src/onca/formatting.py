"""Display formatting shared by the CLI and the agent layer."""

from __future__ import annotations

import math
from collections.abc import Mapping
from typing import TYPE_CHECKING

from onca.validation_wording import short_label, supported

if TYPE_CHECKING:
    from onca.results import AnalysisResults, ReferenceComparison
    from onca.tools.base import Param, ToolResult


def percentile_ordinal(percentile: float) -> str:
    """A percentile rounded to a whole number with its English ordinal suffix ("72nd")."""
    n = int(f"{percentile:.0f}")
    suffix = "th" if 11 <= n % 100 <= 13 else {1: "st", 2: "nd", 3: "rd"}.get(n % 10, "th")
    return f"{n}{suffix}"


def reference_line(c: ReferenceComparison, caveat_note: str, labels: str = "") -> str:
    """One reference percentile line; ``caveat_note`` (e.g. " (see caveat above)") is added only
    when the comparison carries a caveat. ``labels``: the measure's two labels, or "" when the
    analysis was saved before them. Shared by the CLI, the report and the browser page."""
    if labels:
        remark = "" if supported(labels) else f" ({short_label(labels)})"
    else:
        remark = "" if c.validated else " (not validated)"
    return (
        f"{c.feature} = {c.value:g}: {percentile_ordinal(c.percentile)} percentile of "
        f"{c.cancer_type} (n={c.cohort_size})" + remark + (caveat_note if c.caveat else "")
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


def ploidy_problem(ploidy: float | None) -> str | None:
    """Why a supplied ploidy is unusable, or None when it is fine."""
    if ploidy is None or (math.isfinite(ploidy) and ploidy > 0):
        return None
    return f"ploidy must be a number above 0 (got {ploidy:g})."


def _param_text(value: Param) -> str:
    numeric = isinstance(value, int | float) and not isinstance(value, bool)
    return f"{value:g}" if numeric else str(value)


def custom_params_note(params: Mapping[str, Mapping[str, Param]]) -> str | None:
    """The "custom parameters in use" line `onca analyse` prints, or None for standard
    settings. ``params`` is tool -> {key: value}, as resolve_user_params returns it (or
    params_from_results for a saved analysis). Shared by the CLI and the browser page."""
    listed = "; ".join(f"{k} = {_param_text(v)}" for ov in params.values() for k, v in ov.items())
    if not listed:
        return None
    return f"Note: custom parameters in use: {listed}. No check covers results made with them."


def tool_status_line(r: ToolResult) -> str:
    """One tool's "[status] title: summary-or-reason" line, as `onca analyse` prints it."""
    return f"[{r.status.value}] {r.title}: {r.summary or r.reason}"


def licence_line(results: AnalysisResults) -> str | None:
    """The CIN signatures licence notice line `onca analyse` prints, or None."""
    from onca.tools.base import ToolStatus

    cin = results.tool_results.get("cin_signatures")
    if cin is None or cin.status is not ToolStatus.OK:
        return None
    notice = cin.data.get("licence_notice")
    return f"Licence: {notice}" if notice else None
