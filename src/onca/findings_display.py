"""The report's finding entries, grouped by genome location (traceable report, spec 5.2).

Deterministic: every entry is built from the local evidence bundle and the saved results, with
the wording of ``onca.evidence.explain``. Nothing here builds a model request, draws a figure or
checks whether a figure file exists; figures are named by number only ("Figure 3 (regions)").
"""

from __future__ import annotations

import re
from collections.abc import Sequence
from typing import Any

from pydantic import BaseModel

from onca import subclonal_display as sd
from onca.evidence.explain import (
    compact_measured,
    compact_sensitivity,
    finding_row,
    margin_kind,
    margin_text,
    readable_point,
    validation_word,
)
from onca.evidence.model import EvidenceBundle, Finding, Pointer
from onca.genome import CHROMOSOMES
from onca.precision import display
from onca.results import AnalysisResults

FIGURE_NAMES: dict[int, str] = {
    1: "genome-wide copy number",
    2: "arm map",
    3: "regions",
    5: "evolution path",
    6: "evolution map",
    7: "arm bars",
    8: "type panel",
    9: "SNV clonality",
}
# An amplification region covering at least this share of one arm is flagged as arm-scale
# (Claude Science review of the 6p claim; display only, no method change).
ARM_SCALE_SHARE: float = 0.9
TOP_CIN = 3

GENOME_KEY = "genome"
GENOME_TITLE = "Genome-wide"
GENOME_LOCATION = "genome-wide"
SUBCLONAL_ID = "subclonal"
_GENOME_IDS = (
    "ploidy",
    "purity",
    "wgd",
    "fga",
    "wgii",
    "loh_fraction",
    "homdel_fraction",
    "aneuploidy_score",
)
_FIGURES_BY_ID: dict[str, list[int]] = {
    "ploidy": [1],
    "fga": [1],
    "wgii": [1],
    "loh_fraction": [1],
    "homdel_fraction": [1],
    "wgd": [1],
    "aneuploidy_score": [2, 7],
    SUBCLONAL_ID: [9],
    "evolution": [5, 6],
}
_FIGURES_BY_KIND: dict[str, list[int]] = {"arm": [2, 7], "region": [3], "gene": [3], "cin": [8]}
_ARM_REGION_STATE = {
    "gain": ("amplification", "amplified"),
    "loss": ("deep_deletion", "deep-deleted"),
}
_REGION_TITLES = {"amplification": "Amplified region", "deep_deletion": "Deep-deleted region"}


def figure_text(n: int) -> str:
    """ "Figure 3 (regions)"."""
    return f"Figure {n} ({FIGURE_NAMES[n]})"


def figures_for(finding_id: str) -> list[int]:
    """The figures that show a finding (spec 5.2 table); [] for kinds no figure shows."""
    if finding_id in _FIGURES_BY_ID:
        return list(_FIGURES_BY_ID[finding_id])
    kind, sep, _ = finding_id.partition(":")
    return list(_FIGURES_BY_KIND.get(kind, [])) if sep else []


def top_cin(findings: Sequence[Finding]) -> list[Finding]:
    """The CIN signature findings with the highest activity (ties keep the bundle's order)."""
    active = [
        f
        for f in findings
        if f.id.startswith("cin:")
        and f.status == "ok"
        and isinstance(f.value, int | float)
        and not isinstance(f.value, bool)
    ]
    return sorted(active, key=lambda f: -float(f.value or 0))[:TOP_CIN]


class GeneTrace(BaseModel):
    symbol: str
    chromosome: str
    start: int
    end: int
    copy_number: float
    state: str
    segment_ids: list[str]


class FindingEntry(BaseModel):
    finding_id: str
    title: str
    location: str
    figures: list[int]
    evidence: str
    status: str
    fragile: str | None = None
    arm_scale: str | None = None
    detail: list[str]
    genes: list[GeneTrace]


class FindingGroup(BaseModel):
    key: str
    title: str
    entries: list[FindingEntry]


class FindingsView(BaseModel):
    groups: list[FindingGroup]
    quiet_chromosomes: list[str]


# ---- table values (rows read from disk hold strings) -------------------------------------


def _num(value: Any) -> float | None:
    try:
        return None if value in (None, "") else float(value)
    except (TypeError, ValueError):
        return None


def _int(value: Any) -> int:
    return int(float(value))


def _names(value: Any) -> list[str]:
    """A ;-separated list as written to disk, or the list itself."""
    if isinstance(value, str):
        return [x for x in value.split(";") if x]
    return [str(x) for x in value or []]


def _chromosome_order(chromosome: str) -> tuple[int, str]:
    if chromosome in CHROMOSOMES:
        return CHROMOSOMES.index(chromosome), ""
    return len(CHROMOSOMES), chromosome


# ---- shared text -------------------------------------------------------------------------


def _cutoff_text(f: Finding) -> str:
    """ " (cutoff 80%, margin +12.0 points, borderline)", as in the Evidence section."""
    if f.margin is None or f.threshold is None:
        return ""
    margin = margin_text(f.margin, f.margin_units, signed=True)
    cutoff = display(margin_kind(f.margin_units), f.threshold)
    borderline = ", borderline" if f.borderline else ""
    return f" (cutoff {cutoff}, margin {margin}{borderline})"


def _fragile(f: Finding) -> str | None:
    s = f.sensitivity
    if s.status != "changes" or not s.changed_at:
        return None
    points = ", ".join(readable_point(p) for p in s.changed_at)
    return f"depends on assumptions: changes at {points}"


def _pointer_detail(p: Pointer) -> str:
    source = f"evidence/{p.table}.csv"
    if p.keys:
        return f"{p.key_column} {', '.join(p.keys)} ({source})"
    if p.filter:
        return f"{source} ({p.filter})"
    return source


def _detail(f: Finding, extra: Sequence[str] = ()) -> list[str]:
    """Rule, evidence rows and file, sensitivity and the values tested, then the finding id."""
    lines = [f"rule: {f.rule}"] if f.rule else []
    lines += [_pointer_detail(p) for p in f.evidence]
    lines.append(f"sensitivity: {compact_sensitivity(f)}")
    if f.sensitivity.tested:
        tested = ", ".join(readable_point(p) for p in f.sensitivity.tested)
        lines.append(f"sensitivity values tested: {tested}")
    return [*lines, *extra, f"finding id: {f.id}"]


def _entry(
    f: Finding,
    *,
    title: str,
    location: str,
    evidence: str,
    detail: list[str],
    arm_scale: str | None = None,
    genes: list[GeneTrace] | None = None,
) -> FindingEntry:
    if f.status != "ok":
        # A refusal: the reason is the evidence; no figure, no assumption marker, no rows.
        return FindingEntry(
            finding_id=f.id,
            title=title,
            location=location,
            figures=[],
            evidence=f"{f.status} — {f.reason or 'no reason recorded'}",
            status=validation_word(f),
            detail=[],
            genes=[],
        )
    return FindingEntry(
        finding_id=f.id,
        title=title,
        location=location,
        figures=figures_for(f.id),
        evidence=evidence,
        status=validation_word(f),
        fragile=_fragile(f),
        arm_scale=arm_scale,
        detail=detail,
        genes=genes or [],
    )


# ---- genome-wide -------------------------------------------------------------------------


def _genome_entry(f: Finding, bundle: EvidenceBundle) -> FindingEntry:
    measured = compact_measured(f, bundle)
    call = (f.call or "").replace("_", " ")
    text = f.display or call
    if measured:
        text = f"{call} — {measured}" if call else measured
    return _entry(
        f,
        title=f.title,
        location=GENOME_LOCATION,
        evidence=text + _cutoff_text(f),
        detail=_detail(f),
    )


def _subclonal_entry(results: AnalysisResults) -> FindingEntry | None:
    ev = results.subclonal
    if ev is None:
        return None
    if ev.answer == "not_enough_data":
        reasons = "; ".join(ev.reasons) or "no reason recorded"
        return FindingEntry(
            finding_id=SUBCLONAL_ID,
            title=sd.SECTION_HEADING,
            location=GENOME_LOCATION,
            figures=[],
            evidence=f"not enough data — {reasons}",
            status=sd.badge(ev),
            detail=[],
            genes=[],
        )
    evidence = f"{sd.ANSWER_PREFIX}{sd.ANSWER_WORDS[ev.answer]}"
    if (cf := sd.clonal_fraction_text(ev)) is not None:
        # The fraction has its own status; named only when it differs from the entry's status
        # (as a phrase, not an inline "(not validated)" tag).
        own = sd.clonal_fraction_badge(ev)
        evidence += f"; approximate clonal fraction {cf}"
        # One status word per entry: the fraction's caveat is worded, not a second label.
        evidence += " (a rough estimate, accuracy unchecked)" if own != sd.badge(ev) else ""
    return FindingEntry(
        finding_id=SUBCLONAL_ID,
        title=sd.SECTION_HEADING,
        location=GENOME_LOCATION,
        figures=figures_for(SUBCLONAL_ID),
        evidence=evidence,
        status=sd.badge(ev),
        detail=[
            sd.heading(ev),
            *sd.clonal_fraction_notes(ev),
            sd.FOOTER,
            f"finding id: {SUBCLONAL_ID}",
        ],
        genes=[],
    )


def _genome_group(bundle: EvidenceBundle, results: AnalysisResults) -> FindingGroup:
    by_id = {f.id: f for f in bundle.findings}
    chosen = [by_id[i] for i in _GENOME_IDS if i in by_id] + top_cin(bundle.findings)
    entries = [_genome_entry(f, bundle) for f in chosen]
    if (sub := _subclonal_entry(results)) is not None:
        entries.append(sub)
    return FindingGroup(key=GENOME_KEY, title=GENOME_TITLE, entries=entries)


# ---- arms --------------------------------------------------------------------------------


def _arm_genes(arm: dict[str, Any] | None, state: str, bundle: EvidenceBundle) -> list[str]:
    """Panel genes at `state` whose midpoint lies inside the arm's span."""
    if arm is None:
        return []
    lo, hi, chromosome = _int(arm["start"]), _int(arm["end"]), str(arm["chromosome"])
    return [
        str(g["symbol"])
        for g in bundle.tables.get("genes", [])
        if str(g["chromosome"]) == chromosome
        and g["state"] == state
        and lo <= (_int(g["start"]) + _int(g["end"])) / 2 <= hi
    ]


def _arm_entry(f: Finding, bundle: EvidenceBundle) -> tuple[str, FindingEntry]:
    arm_name = f.id.removeprefix("arm:")
    row = finding_row(f, bundle, "arms")
    chromosome = str(row["chromosome"]) if row else arm_name[:-1]
    call = f.call or ""
    genes = _arm_genes(row, call, bundle)
    evidence = (compact_measured(f, bundle) or f.display) + _cutoff_text(f)
    if genes:
        evidence += f"; {len(genes)} panel genes at {call}"
    # Genes past the arm's call (amplified on a gained arm, deep-deleted on a lost one) are
    # named only in their region entry; the arm says how many and where to find them.
    region_state, word = _ARM_REGION_STATE.get(call, ("", ""))
    if region_state and (in_region := _arm_genes(row, region_state, bundle)):
        evidence += f"; {len(in_region)} panel genes {word}, named in the region entry"
    extra = [f"panel genes at {call}: {', '.join(genes)}"] if genes else []
    entry = _entry(
        f,
        title=f"{arm_name} {call}".strip(),
        location=f"{arm_name} (arm)",
        evidence=evidence,
        detail=_detail(f, extra),
    )
    return chromosome, entry


# ---- regions -----------------------------------------------------------------------------


def _gene_traces(region: dict[str, Any], bundle: EvidenceBundle) -> list[GeneTrace]:
    rows = {str(g["symbol"]): g for g in bundle.tables.get("genes", [])}
    segment_ids = _names(region.get("segment_ids"))
    traces = []
    for symbol in _names(region.get("genes")):
        g = rows.get(symbol)
        if g is None or (cn := _num(g.get("copy_number"))) is None:
            continue
        traces.append(
            GeneTrace(
                symbol=symbol,
                chromosome=str(g["chromosome"]),
                start=_int(g["start"]),
                end=_int(g["end"]),
                copy_number=cn,
                state=str(g["state"]),
                segment_ids=segment_ids,
            )
        )
    return traces


def _gene_trace_text(genes: list[GeneTrace]) -> str:
    return "Genes: " + "; ".join(
        f"{g.symbol} chr{g.chromosome}:{display('coordinate', g.start)}-"
        f"{display('coordinate', g.end)} {g.copy_number:.2f} copies ({', '.join(g.segment_ids)})"
        for g in genes
    )


def _named_level(
    kind: str, genes: list[GeneTrace], bundle: EvidenceBundle
) -> tuple[str, str, str, bool] | None:
    """(copy-number text, cutoff, smallest margin, borderline) of the named genes in the
    region's own state, from their deciding (lowest overlapping) copy number; None if none."""
    rows = {str(g["symbol"]): g for g in bundle.tables.get("genes", [])}
    by_id = {f.id: f for f in bundle.findings}
    lows: list[float] = []
    margins: list[float] = []
    cutoffs: list[float] = []
    borderline = False
    for g in genes:
        if g.state != kind:
            continue
        row, finding = rows[g.symbol], by_id.get(f"gene:{g.symbol}")
        low, margin = _num(row.get("min_cn")), _num(row.get("margin"))
        if low is None or margin is None or finding is None or finding.threshold is None:
            continue
        lows.append(low)
        margins.append(margin)
        cutoffs.append(finding.threshold)
        borderline = borderline or str(row.get("borderline")).lower() == "true"
    if not lows:
        return None
    levels = sorted({display("copy_number", x) for x in lows}, key=float)
    level = levels[0] if len(levels) == 1 else f"{levels[0]}-{levels[-1]}"
    cutoff = display("copy_number", min(cutoffs) if kind == "amplification" else max(cutoffs))
    margin = margin_text(min(margins), "copies", signed=True)
    return level, cutoff, margin, borderline


def _arm_scale(
    region: dict[str, Any], level: tuple[str, str, str, bool] | None, bundle: EvidenceBundle
) -> str | None:
    """The arm-scale flag for an amplification region covering most of one arm."""
    chromosome = str(region["chromosome"])
    start, end = _int(region["start"]), _int(region["end"])
    best: tuple[float, str] | None = None
    for arm in bundle.tables.get("arms", []):
        if str(arm["chromosome"]) != chromosome:
            continue
        lo, hi = _int(arm["start"]), _int(arm["end"])
        overlap = min(end, hi) - max(start, lo) + 1
        share = overlap / (hi - lo + 1)
        if overlap > 0 and (best is None or share > best[0]):
            best = (share, str(arm["arm"]))
    if best is None or best[0] < ARM_SCALE_SHARE:
        return None
    spans = f"spans {display('fraction', min(best[0], 1.0))} of {best[1]}"
    if level is None:
        return f"{spans}: an arm-level gain at this ploidy, not a focal amplification"
    copies, cutoff = level[0], level[1]
    return (
        f"{spans}: an arm-level gain to {copies} copies at this ploidy (cutoff {cutoff}), "
        "not a focal amplification"
    )


def _region_entry(f: Finding, bundle: EvidenceBundle) -> tuple[str, FindingEntry]:
    region = finding_row(f, bundle, "regions")
    kind = f.call or (str(region["type"]) if region else "")
    title = _REGION_TITLES.get(kind, "Region")
    if region is None:
        rest = f.id.removeprefix("region:")
        chromosome = rest.rsplit("-", 2)[1] if rest.count("-") >= 2 else rest
        return chromosome, _entry(
            f, title=title, location=f"chr{chromosome}", evidence=f.display, detail=_detail(f)
        )
    chromosome = str(region["chromosome"])
    location = (
        f"chr{chromosome}:{display('coordinate', _int(region['start']))}-"
        f"{display('coordinate', _int(region['end']))}"
    )
    genes = _gene_traces(region, bundle)
    level = _named_level(kind, genes, bundle)
    peak = "peak" if kind == "amplification" else "lowest"
    evidence = f"{peak} copy number {f.display}"
    if level is not None:
        copies, cutoff, margin, borderline = level
        smallest = "margin" if "-" not in copies else "smallest margin"
        evidence += (
            f"; named genes at {copies} (cutoff {cutoff}, {smallest} {margin}"
            f"{', borderline' if borderline else ''})"
        )
    elif not genes:
        evidence += "; no panel genes"
    genes = sorted(genes, key=lambda g: (g.start, g.end))
    if genes:
        evidence += "; genes " + ", ".join(g.symbol for g in genes)
    arm_scale = _arm_scale(region, level, bundle) if kind == "amplification" else None
    entry = _entry(
        f,
        title=title,
        location=location,
        evidence=evidence,
        detail=([_gene_trace_text(genes)] if genes else []) + _detail(f),
        arm_scale=arm_scale,
        genes=genes,
    )
    return chromosome, entry


# ---- the view ----------------------------------------------------------------------------


def build_findings(bundle: EvidenceBundle, results: AnalysisResults) -> FindingsView:
    """Genome-wide entries first, then one group per chromosome (gained or lost arms, then
    regions), in natural order; chromosomes with nothing called are listed, not grouped."""
    arms: dict[str, list[FindingEntry]] = {}
    regions: dict[str, list[FindingEntry]] = {}
    for f in bundle.findings:
        if f.id.startswith("arm:") and f.status == "ok" and f.call in ("gain", "loss"):
            chromosome, entry = _arm_entry(f, bundle)
            arms.setdefault(chromosome, []).append(entry)
        elif f.id.startswith("region:"):
            chromosome, entry = _region_entry(f, bundle)
            regions.setdefault(chromosome, []).append(entry)
    called = sorted(set(arms) | set(regions), key=_chromosome_order)
    groups = [_genome_group(bundle, results)] + [
        FindingGroup(
            key=c, title=f"Chromosome {c}", entries=[*arms.get(c, []), *regions.get(c, [])]
        )
        for c in called
    ]
    seen = {
        str(row["chromosome"])
        for table in ("arms", "segments")
        for row in bundle.tables.get(table, [])
    }
    quiet = sorted(seen - set(called), key=_chromosome_order)
    return FindingsView(groups=groups, quiet_chromosomes=quiet)


# ---- calls that depend on assumptions ----------------------------------------------------

TIMES = "×"  # noqa: RUF001
NO_ASSUMPTIONS = "No call changed under the sensitivity checks."
_PLOIDY_LABEL = re.compile(r"ploidy ([+-]\d+\.\d+) \((\d+\.\d+)\)")


class AssumptionLine(BaseModel):
    text: str
    finding_ids: list[str]


def _join(items: Sequence[str], last: str = "and") -> str:
    if len(items) <= 2:
        return f" {last} ".join(items)
    return f"{', '.join(items[:-1])} {last} {items[-1]}"


def _conditions(changed_at: Sequence[str], estimate: float | None = None) -> str:
    """The sensitivity points a call changes at: the ploidy shifts in words, others as they are."""
    shifts: list[tuple[float, float]] = []
    others: list[str] = []
    for label in changed_at:
        m = _PLOIDY_LABEL.fullmatch(label)
        if m:
            shifts.append((float(m.group(1)), float(m.group(2))))
        else:
            others.append(label)
    shifts.sort(key=lambda s: abs(s[0]))
    parts: list[str] = []
    if shifts:
        moves = []
        for word, sign in (("raised", 1), ("lowered", -1)):
            amounts = [f"{abs(d):.2f}" for d, _ in shifts if d * sign > 0]
            if amounts:
                moves.append(f"{word} by {' or '.join(amounts)}")
        values = _join([f"{v:.4f}" for _, v in shifts])
        shown = f"{estimate if estimate is not None else shifts[0][1] - shifts[0][0]:.4f}"
        parts.append(
            f"if ploidy is {' or '.join(moves)} (tested at {values}; Onca's estimate {shown})"
        )
    if others:
        parts.append(f"at {', '.join(others)}")
    text = " or ".join(parts)
    if shifts and estimate is not None:
        moved = next((v for _, v in shifts if round(v) != round(estimate)), None)
        if moved is not None:
            text += (
                f"; the baseline copy number changes from {round(estimate)} to {round(moved)} there"
            )
    return text


def _ploidy_estimate(bundle: EvidenceBundle) -> float | None:
    """Onca's ploidy estimate: the bundle's ploidy finding value."""
    f = next((x for x in bundle.findings if x.id == "ploidy"), None)
    v = f.value if f is not None else None
    return float(v) if isinstance(v, int | float) and not isinstance(v, bool) else None


def _arm_of(chromosome: str, position: float, bundle: EvidenceBundle) -> str:
    for arm in bundle.tables.get("arms", []):
        if str(arm["chromosome"]) == chromosome and _int(arm["start"]) <= position <= _int(
            arm["end"]
        ):
            return str(arm["arm"])
    return chromosome


def _region_facts(f: Finding, bundle: EvidenceBundle) -> tuple[str, str, list[GeneTrace]]:
    """(kind, chromosome, gene traces) of a region finding."""
    region = finding_row(f, bundle, "regions")
    if region is None:
        rest = f.id.removeprefix("region:")
        kind, _, tail = rest.partition("-")
        return f.call or kind, tail.rsplit("-", 1)[0] if "-" in tail else tail, []
    return f.call or str(region["type"]), str(region["chromosome"]), _gene_traces(region, bundle)


def _listed(f: Finding) -> bool:
    return f.status == "ok" and (bool(f.sensitivity.changed_at) or f.borderline is True)


def _region_line(
    kind: str,
    group: list[tuple[Finding, str, list[GeneTrace]]],
    bundle: EvidenceBundle,
    folded: dict[str, Finding],
) -> AssumptionLine:
    noun, gene_word = (
        ("amplification", "amplified")
        if kind == "amplification"
        else ("deep-deletion", "deep-deleted")
    )
    counts: dict[str, int] = {}
    for _, chromosome, _ in group:
        counts[chromosome] = counts.get(chromosome, 0) + 1
    where = ", ".join(f"chr{c}" if n == 1 else f"chr{c} {TIMES}{n}" for c, n in counts.items())
    n = len(group)
    ids = [f.id for f, _, _ in group]
    on_arm: dict[str, int] = {}
    for _, _, genes in group:
        for g in genes:
            if f"gene:{g.symbol}" in folded and f"gene:{g.symbol}" not in ids:
                ids.append(f"gene:{g.symbol}")
                arm = _arm_of(g.chromosome, (g.start + g.end) / 2, bundle)
                on_arm[arm] = on_arm.get(arm, 0) + 1
    text = f"{n} {noun} region{'s' if n != 1 else ''} ({where})"
    if on_arm:
        text += ", including " + _join(
            [f"the {k} {gene_word} genes on {arm}" for arm, k in on_arm.items()]
        )
    verb = "is" if n == 1 else "are"
    cond = _conditions(group[0][0].sensitivity.changed_at, _ploidy_estimate(bundle))
    text += f" {verb} no longer called {cond}"
    return AssumptionLine(text=text, finding_ids=ids)


def _arm_key(name: str) -> tuple[int, str]:
    m = re.match(r"(\d+|[XY])(.*)", name)
    if m is None:
        return (99, name)
    chrom = int(m.group(1)) if m.group(1).isdigit() else 23
    return (chrom, m.group(2))


def _group_line(
    fs: list[Finding],
    cond: tuple[str, ...],
    prefix: str,
    one: str,
    many: str,
    named: bool,
    estimate: float | None,
) -> AssumptionLine:
    """One line for every arm (or panel gene) call that changes at the same sensitivity points."""
    n = len(fs)
    names = [f.id.removeprefix(prefix) for f in fs]
    if prefix == "arm:":
        names.sort(key=_arm_key)
        listed = f" ({', '.join(names)})"
    else:
        hot = [
            f.id.removeprefix(prefix)
            for f in fs
            if f.call and ("amplif" in f.call or "deep" in f.call)
        ]
        listed = f" ({', '.join(hot)})" if named and hot else ""
    verb = "changes" if n == 1 else "change"
    text = f"{n} {one if n == 1 else many}{listed} {verb} {_conditions(cond, estimate)}"
    return AssumptionLine(text=text, finding_ids=[f.id for f in fs])


def assumption_lines(bundle: EvidenceBundle, results: AnalysisResults) -> list[AssumptionLine]:
    """Calls that change under a sensitivity check or sit close to a cutoff: region lines
    (regions with the same change merge; gene findings inside them are folded in), then other
    changed findings, then borderline calls. Empty when nothing depends on an assumption."""
    listed = [f for f in bundle.findings if _listed(f)]
    regions = [f for f in listed if f.id.startswith("region:") and f.sensitivity.changed_at]
    facts = {f.id: _region_facts(f, bundle) for f in regions}
    in_region = {f"gene:{g.symbol}" for f in regions for g in facts[f.id][2]}
    folded = {f.id: f for f in listed if f.id in in_region}
    lines: list[AssumptionLine] = []
    groups: dict[tuple[str, tuple[str, ...]], list[tuple[Finding, str, list[GeneTrace]]]] = {}
    for f in regions:
        kind, chromosome, genes = facts[f.id]
        groups.setdefault((kind, tuple(f.sensitivity.changed_at)), []).append(
            (f, chromosome, genes)
        )
    lines += [_region_line(kind, g, bundle, folded) for (kind, _), g in groups.items()]
    claimed = {f.id for f in regions} | set(folded)
    estimate = _ploidy_estimate(bundle)
    changed = [f for f in listed if f.id not in claimed and f.sensitivity.changed_at]
    for prefix, one, many, named in (
        ("arm:", "arm call", "arm calls", False),
        ("gene:", "panel gene call", "panel gene calls", True),
    ):
        by_cond: dict[tuple[str, ...], list[Finding]] = {}
        for f in changed:
            if f.id.startswith(prefix):
                by_cond.setdefault(tuple(f.sensitivity.changed_at), []).append(f)
        for cond, fs in by_cond.items():
            lines.append(_group_line(fs, cond, prefix, one, many, named, estimate))
    for f in changed:
        if not f.id.startswith(("arm:", "gene:")):
            cond = _conditions(f.sensitivity.changed_at, estimate)
            lines.append(AssumptionLine(text=f"{f.title}: changes {cond}", finding_ids=[f.id]))
    for f in listed:
        if f.id not in claimed and not f.sensitivity.changed_at:
            margin = (
                f" (margin {margin_text(f.margin, f.margin_units, signed=True)})"
                if f.margin is not None
                else ""
            )
            lines.append(AssumptionLine(text=f"Borderline: {f.title}{margin}", finding_ids=[f.id]))
    return lines
