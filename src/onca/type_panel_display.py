"""How a saved TypePanel is worded on every surface (report, CLI, browser, chat).

All copy here is fixed by the type panel plan's Global Constraints; surfaces never re-word it."""

from __future__ import annotations

from typing import TYPE_CHECKING

from onca import validation_status
from onca.evolution.display import counted_basis, counting_only
from onca.formatting import reference_line
from onca.type_panel import MEASURE_NAMES, load_type_panel, share_with_range
from onca.type_panel_compute import reference_label
from onca.validation_wording import supported

if TYPE_CHECKING:
    from onca.results import AnalysisResults, ReferenceComparison
    from onca.type_panel_compute import PanelRow, TypePanel

CIN = "cin_signatures."
CIN_NAME = "CIN signature "  # how measure_name starts for a signature
UNAVAILABLE_HEADING = "How this tumour compares with TCGA"
NOT_AVAILABLE_OLD = (
    f"{UNAVAILABLE_HEADING}: not available for analyses saved before this feature; "
    "re-run the analysis to see it."
)
NO_TYPE_GIVEN = f"{UNAVAILABLE_HEADING}: add a cancer type to see this comparison."
PAN_CANCER_ONLY = f"{UNAVAILABLE_HEADING}: pan-cancer only (no TCGA cancer type chosen)."
PANEL_QC_NOTE = "Not reliable for this comparison (input quality fails)."


def ordinal(n: int) -> str:
    """1st, 2nd, 3rd, 4th, 11th-13th, 21st, 101st, 111th."""
    suffix = "th" if 11 <= n % 100 <= 13 else {1: "st", 2: "nd", 3: "rd"}.get(n % 10, "th")
    return f"{n}{suffix}"


def _whole(x: float) -> int:
    return int(f"{x:.0f}")


def _value(x: float) -> str:
    return f"{round(x, 4):g}"


def measure_name(measure: str) -> str:
    if measure.startswith(CIN):
        return f"{CIN_NAME}{measure.removeprefix(CIN)}"
    return MEASURE_NAMES.get(measure, measure)


def panel_heading(r: TypePanel) -> str:
    return f"How this tumour compares with TCGA {r.cancer_type} (n = {r.n})"


def panel_source(r: TypePanel) -> str:
    return (
        f"TCGA group: ASCAT segments from SNP arrays, QC-passing tumours (panel {r.panel_version})."
    )


PERCENTILE_WITHHELD = "no percentile (too little of the genome was covered to compare)"


def _percentile_text(row: PanelRow, cancer_type: str) -> str:
    if row.percentile_withheld:
        return PERCENTILE_WITHHELD
    group, the = f"{row.n} TCGA {cancer_type} tumours", ""
    if row.measure.startswith(CIN):  # tumours too quiet for signatures have no value to rank
        group, the = f"{group} with enough copy-number events for CIN signatures", "the "
    if row.percentile is None or row.lo is None or row.hi is None:
        return f"no percentile (all {group} have the same value)"
    return (
        f"{ordinal(_whole(row.percentile))} percentile "
        f"({ordinal(_whole(row.lo))}-{ordinal(_whole(row.hi))}) of {the}{group}"
    )


def row_labels(row: PanelRow) -> str:
    """The measure's two labels, or its old status in a panel saved before them."""
    if row.labels is not None:
        return row.labels
    return "validated" if row.validated else "not validated"


def panel_rows(r: TypePanel) -> list[dict[str, str]]:
    """One dict per measure: measure, value, percentile, badge, reason and the full text line."""
    out: list[dict[str, str]] = []
    for row in r.rows:
        name, value = measure_name(row.measure), _value(row.value)
        pct = _percentile_text(row, r.cancer_type)
        out.append(
            {
                "measure": name,
                "value": value,
                "percentile": pct,
                "badge": row_labels(row),
                "reason": (row.reason or "").strip(),
                "text": f"{name}: {value} — {pct}",
            }
        )
    return out


def doubling_line(r: TypePanel) -> str:
    said = {True: "yes", False: "no", None: "unknown"}[r.doubled]
    if r.doubling_custom and r.doubled is not None:
        return (
            f"Doubled: {said}, by custom genome-doubling settings; not compared with the TCGA "
            f"{r.cancer_type} tumours, which were called with the standard ones"
        )
    pct, lo, hi = share_with_range(r.doubled_k, r.doubled_n)
    return (
        f"Doubled: {said} — {r.doubled_k} of {r.doubled_n} TCGA {r.cancer_type} tumours are "
        f"doubled ({_whole(pct)}%, {_whole(lo)}-{_whole(hi)}%)"
    )


# TypePanel.departures_missing -> the words every surface uses.
DEPARTURES_MISSING = {
    "no_path": "not available, because this cancer type has no evolution path",
    "no_validated_label": "not counted, because no arm event of this tumour has {basis}",
    "no_arm_called": "not counted, because no chromosome arm of this tumour could be called",
}


def _is_old(r: TypePanel) -> bool:
    """Whether the panel was saved before the two labels."""
    return any(row.labels is None for row in r.rows)


def _counted_only(r: TypePanel) -> str:
    """Which events the departures count."""
    return counting_only(_is_old(r))


def _missing_words(r: TypePanel, why: str) -> str:
    return DEPARTURES_MISSING[why].format(basis=counted_basis(_is_old(r)))


def departures_line(r: TypePanel) -> str:
    if r.departures is None:
        if r.departures_missing is not None:
            return f"Departures from the type's path: {_missing_words(r, r.departures_missing)}"
        if r.doubled is False:
            return (
                "Departures from the type's path: not available (no doubling detected; "
                "departures are measured against the doubled path)"
            )
        return "Departures from the type's path: not available"
    return f"Departures from the type's path: {r.departures} ({_counted_only(r)}; no percentile)"


def departures_value(r: TypePanel) -> str:
    """The departures count as a value for the model's slot: no brackets, because the model
    often wraps a slot in its own ("0, counting only ..."). The panel line keeps
    its bracketed basis (departures_line)."""
    if r.departures is None:
        if r.departures_missing is not None:
            return _missing_words(r, r.departures_missing)
        if r.doubled is False:
            return (
                "not available: no doubling detected, and departures are measured against the "
                "doubled path"
            )
        return "not available"
    return f"{r.departures}, {_counted_only(r)}"


def panel_unavailable(results: AnalysisResults, *, name_type: bool = True) -> str | None:
    """Why there is no panel, or None when one is saved. A type the packaged panel knows, with
    nothing saved, means the analysis predates the feature. ``name_type=False`` leaves out a
    type with no TCGA group: it is the user's own text and must not leave the machine."""
    if results.type_panel is not None:
        return None
    if not results.cancer_type:
        return NO_TYPE_GIVEN
    # Imported here: onca.reference.store imports onca.results.
    from onca.reference.store import PANCAN

    code = results.cancer_type.strip().upper()
    if code == PANCAN:
        return PAN_CANCER_ONLY
    if code in load_type_panel().types:
        return NOT_AVAILABLE_OLD
    if not name_type:
        return f"{UNAVAILABLE_HEADING}: no TCGA group for this cancer type."
    return f"{UNAVAILABLE_HEADING}: no TCGA group for cancer type {results.cancer_type}."


def _qc_failed(results: AnalysisResults) -> bool:
    return results.qc is not None and results.qc.verdict == "fails"


def panel_markdown(results: AnalysisResults) -> list[str]:
    """The report subsection (### heading), placed after the genome-wide measures."""
    r = results.type_panel
    if r is None:
        why = str(panel_unavailable(results))
        lines = [f"### {UNAVAILABLE_HEADING}", "", why, ""]
        if why != NOT_AVAILABLE_OLD and results.reference_comparisons:
            lines += [
                "- "
                + reference_line(c, f" (caveat: {c.caveat})", reference_label(results, c.feature))
                for c in results.reference_comparisons
            ] + [""]
        return lines
    lines = [f"### {panel_heading(r)}", "", panel_source(r), ""]
    if _qc_failed(results):
        lines += [f"Note: {PANEL_QC_NOTE}", ""]
    # Only the three strongest CIN signatures are listed; the rest are in figure 8.
    cin = sorted((x for x in r.rows if x.measure.startswith(CIN)), key=lambda x: -x.value)
    keep = {id(x) for x in cin[:3]}
    items = [
        row["text"] + _row_note(raw, row)
        for raw, row in zip(r.rows, panel_rows(r), strict=True)
        if not raw.measure.startswith(CIN) or id(raw) in keep
    ]
    if len(cin) > 3:
        items.append(
            f"{len(cin) - 3} other CIN signatures: weaker activity, shown in figure 8 and "
            "results.json"
        )
    items += [doubling_line(r), departures_line(r)]
    lines += [f"- {t}" for t in items] + [""]
    return lines


def _row_note(raw: PanelRow, row: dict[str, str]) -> str:
    """The bracket after a measure that needs a remark. The labels already give their reason; the
    old status takes it from the saved row."""
    if supported(row["badge"]):
        return ""
    reason = "" if raw.labels is not None else _reason(row["reason"])
    return f" ({row['badge']}{reason})"


def _reason(reason: str) -> str:
    # The full note is in the report's caveats; the row carries only the short reason.
    if reason in (
        validation_status.OUTSIDE_VALIDATED_INPUT_NOTE.strip(),
        validation_status.OLD_OUTSIDE_VALIDATED_INPUT_NOTE.strip(),
    ):
        return ": input outside what the method was checked on"
    return f": {reason}" if reason else ""


def cli_line(results: AnalysisResults) -> str:
    """The one summary line `onca analyse` prints."""
    r = results.type_panel
    if r is None:
        return str(panel_unavailable(results))
    k = len(r.rows)
    line = f"Compared with TCGA {r.cancer_type}: {k} {'measure' if k == 1 else 'measures'}"
    return line + ", see report" + (f" ({PANEL_QC_NOTE})" if _qc_failed(results) else "")


def old_reference_comparisons(results: AnalysisResults) -> list[ReferenceComparison]:
    """The reference-store comparisons still worth showing: all of them for an analysis without
    a panel, and only those for features the panel does not cover when there is one."""
    if results.type_panel is None:
        return list(results.reference_comparisons)
    covered = {row.measure for row in results.type_panel.rows}
    return [c for c in results.reference_comparisons if c.feature not in covered]
