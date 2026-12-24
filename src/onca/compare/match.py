"""Compare two analysed tumours finding by finding (comparison spec §4).

Calls are compared as they were made; nothing is re-analysed. A verdict is clear only when
neither tumour's call is borderline or unstable under its own sensitivity checks."""

from __future__ import annotations

from collections.abc import Sequence

from onca.compare.model import Comparison, Confidence, Kind, Pair, Side, ValuePair, Verdict
from onca.compare.regions import RegionMatch, Span, match_regions, span_of
from onca.compare.tumourset import Tumour
from onca.evidence.explain import validation_word
from onca.evidence.model import Finding
from onca.evolution.labels import arm_states
from onca.evolution.registry import load_evolution_registry
from onca.genome import AUTOSOMES, CHROMOSOMES, autosomal_length
from onca.models import CopyNumberSegment, TumourProfile
from onca.params import PARAMS
from onca.precision import display
from onca.qc import (
    QUALITY_NOT_RUN_TEXT,
    QCVerdict,
    level_word,
    not_run_line,
    unchecked_titles,
    worse_verdict,
)
from onca.tools.base import ToolStatus
from onca.tools.genome_state import LOW_COVERAGE

SEGMENTED_CAVEAT = (
    "Each tumour was segmented separately, so breakpoints are not expected to match exactly."
)
PURITY_CAVEAT = (
    '"Only in" can reflect lower tumour purity or sampling in the other sample, not a real absence.'
)
ARM_BASELINE_CAVEAT = "Arm calls are relative to each tumour's own baseline copy number."
LOH_CAVEAT = (
    "Arms, genes and regions are compared on total copy number only: loss of heterozygosity "
    "without a copy change (copy-neutral LOH) is not compared by arm or gene."
)
# Start of the note on the two amplification cutoffs; an explanation, not a warning.
AMP_CUTOFF_CAVEAT = "Amplification is called against each tumour's own ploidy"
# In every caveat about two labels standing for one input.
SAME_INPUT = "not evidence that two tumours match"

# Calls that mean "nothing happened here", per kind.
EVENT_FREE: dict[str, frozenset[str]] = {
    "wgd": frozenset({"no"}),
    "arm": frozenset({"neutral"}),
    "gene": frozenset({"neutral"}),
}
UNASSESSED = frozenset({"not_called", "not_assessed", "not_covered"})
# Values measured over the autosomes, so they describe only the part each input covers.
AUTOSOMAL_VALUES = frozenset({"ploidy", "fga", "wgii", "loh_fraction", "homdel_fraction"})
VALUE_IDS = ("ploidy", "fga", "wgii", "loh_fraction", "homdel_fraction", "aneuploidy_score")
REGION_TOOL = "gene_cn"
TOOL_KEY = "tool:"  # key prefix of a comparison standing for a whole tool that did not run
VERDICT_TOOLS = frozenset({"wgd", "aneuploidy", "gene_cn"})  # tools whose findings get verdicts
ABSENT_REGION = "no matching region; Onca cannot test how close this tumour came to calling one"
_RANK = {c: i for i, c in enumerate(CHROMOSOMES)}


def unsteady(f: Finding) -> str | None:
    """Why this call cannot support a clear verdict, or None when it can."""
    if f.borderline:
        return "within its borderline margin of the cutoff"
    if f.sensitivity.status == "changes":
        return "the call changes under sensitivity checks"
    if f.sensitivity.status == "not_checked":
        return "sensitivity was not checked"
    return None


def incomparable(fa: Finding, fb: Finding, va: str, vb: str) -> str | None:
    """Why two findings were not made under the same rules, or None when they were."""
    if va != vb:
        return f"made with different Onca versions ({va} and {vb})"
    if fa.tool_version != fb.tool_version:
        return (
            f"made with different versions of the {fa.tool} tool "
            f"({fa.tool_version} and {fb.tool_version})"
        )
    keys_all = set(fa.source.params) | set(fb.source.params)

    def effective(f: Finding) -> dict[str, object]:
        return {
            k: f.source.params.get(k, PARAMS[k].default if k in PARAMS else None) for k in keys_all
        }

    pa, pb = effective(fa), effective(fb)
    if pa != pb:
        keys = sorted(k for k in set(pa) | set(pb) if pa.get(k) != pb.get(k))
        return f"analysed with different parameters ({', '.join(keys)})"
    return None


def panel_mismatch(a: Tumour, b: Tumour) -> str | None:
    """Why gene calls of the two tumours cannot be compared when their gene panels (gene list
    and gene positions) differ, or None."""
    va, vb = (
        str(r.data.get("panel_version")) if (r := t.results.tool_results.get(REGION_TOOL)) else None
        for t in (a, b)
    )
    if va is None or vb is None or va == vb:
        return None
    return f"made with different versions of the Onca gene panel ({va} and {vb})"


def _side(label: str, f: Finding | None) -> Side:
    if f is None:
        return Side(label=label)
    return Side(
        label=label,
        finding_ids=[f.id],
        call=f.call,
        display=f.display,
        value=f.value,
        margin=f.margin,
        margin_units=f.margin_units,
        unsteady=unsteady(f) if f.status == "ok" else None,
        validation=validation_word(f) if f.status == "ok" else "",
    )


def _tool_level(t: Tumour, tool: str) -> Finding | None:
    """The finding standing for a whole tool (id == tool name) when that tool did not finish."""
    f = t.findings().get(tool)
    return f if f is not None and f.status != "ok" else None


def _why_unassessed(label: str, f: Finding | None, tool: Finding | None = None) -> str | None:
    if f is None:
        if tool is not None:
            return f"{label}: {tool.reason or tool.status}"
        return f"{label}: no result"
    if f.status != "ok":
        return f"{label}: {f.reason or f.status}"
    if f.call is None or f.call in UNASSESSED:
        return f"{label}: {(f.call or 'no call').replace('_', ' ')}"
    return None


def _confidence(sides: Sequence[Side]) -> tuple[Confidence, str]:
    reasons = [f"{s.label}: {s.unsteady}" for s in sides if s.unsteady]
    return ("borderline" if reasons else "clear"), "; ".join(reasons)


def compare_calls(
    kind: Kind,
    key: str,
    title: str,
    fa: Finding | None,
    fb: Finding | None,
    la: str,
    lb: str,
    va: str,
    vb: str,
    tool_a: Finding | None = None,
    tool_b: Finding | None = None,
    mismatch: str | None = None,
) -> Comparison:
    a, b = _side(la, fa), _side(lb, fb)

    def result(
        verdict: Verdict,
        reason: str,
        event: bool,
        confidence: Confidence | None = None,
        only_in: str | None = None,
    ) -> Comparison:
        return Comparison(
            kind=kind,
            key=key,
            title=title,
            a=a,
            b=b,
            verdict=verdict,
            reason=reason,
            event=event,
            confidence=confidence,
            only_in=only_in,
        )

    missing = [w for w in (_why_unassessed(la, fa, tool_a), _why_unassessed(lb, fb, tool_b)) if w]
    if missing or fa is None or fb is None or fa.call is None or fb.call is None:
        return result("not_assessed", "; ".join(missing), False)
    why = incomparable(fa, fb, va, vb) or mismatch
    if why:
        return result("not_comparable", why, False)
    free = EVENT_FREE[kind]
    event = fa.call not in free or fb.call not in free
    confidence, reason = _confidence((a, b))
    if fa.call == fb.call:
        return result("shared", reason, event, confidence)
    if fa.call in free:
        return result("only_in", reason, True, confidence, lb)
    if fb.call in free:
        return result("only_in", reason, True, confidence, la)
    return result("different", reason, True, confidence)


def _loh_in(t: Tumour, arm: str) -> bool | None:
    """Whether the arm has LOH in t by the evolution stage's own rule, or None when it cannot be
    told. A segment without alleles is unknown: LOH is ruled out only if it would still be
    ruled out with every such segment in LOH."""
    registry = load_evolution_registry()

    def call(unknown_as_loh: bool) -> str:
        segments = []
        for r in t.bundle.tables.get("segments", []):
            total = float(r["total_cn"])
            known = r.get("major_cn") not in (None, "") and r.get("minor_cn") not in (None, "")
            alleles: tuple[float | None, float | None] = (None, None)
            if known:
                alleles = (float(r["major_cn"]), float(r["minor_cn"]))
            elif unknown_as_loh:
                alleles = (total, 0.0)
            segments.append(
                CopyNumberSegment(
                    chromosome=str(r["chromosome"]),
                    start=int(float(r["start"])),
                    end=int(float(r["end"])),
                    total_cn=total,
                    major_cn=alleles[0],
                    minor_cn=alleles[1],
                )
            )
        profile = TumourProfile(
            sample_label="",
            build=t.results.build,
            source_format="",
            segments=tuple(segments),
            input_sha256="",
        )
        states = arm_states(
            profile,
            {},
            registry.arm_state_dominant_fraction,
            registry.loh_altered,
            registry.loh_neutral,
        )
        return next((s.loh_call for s in states if s.arm == arm), "not_called")

    if call(unknown_as_loh=False) == "loh":
        return True
    return False if call(unknown_as_loh=True) == "no_loh" else None


_EVENT_CALLS = {"gain": "gain", "loss": "loss", "amp": "amplification"}


def event_in(base: Tumour, t: Tumour, event_id: str) -> bool | None:
    """Whether the baseline tumour has t's event (e.g. "8q_gain"), from its own calls. None
    when it was not assessed there, or not under the same rules."""
    name, _, kind = event_id.rpartition("_")
    versions = (base.results.onca_version, t.results.onca_version)
    if kind == "loh":
        return _loh_in(base, name) if versions[0] == versions[1] else None
    fid = f"gene:{name}" if kind == "amp" else f"arm:{name}"
    fa, fb = base.findings().get(fid), t.findings().get(fid)
    if fa is None or fb is None or _why_unassessed(base.label, fa) is not None:
        return None
    if incomparable(fa, fb, *versions) or (kind == "amp" and panel_mismatch(base, t)):
        return None
    return fa.call == _EVENT_CALLS.get(kind)


def _arm_order(key: str) -> tuple[int, str]:
    return (_RANK.get(key[:-1], len(_RANK)), key[-1])


def _keys(a: Tumour, b: Tumour, prefix: str) -> list[str]:
    ids = {i for t in (a, b) for i in t.findings() if i.startswith(prefix)}
    return [i[len(prefix) :] for i in ids]


def _where(spans: Sequence[Span]) -> str:
    return "; ".join(
        f"chr{s.chromosome}:{display('coordinate', s.start)}-{display('coordinate', s.end)}"
        for s in spans
    )


def _region_side(t: Tumour, spans: Sequence[Span]) -> Side:
    found = t.findings()
    hits = [f for s in spans if (f := found.get(f"region:{s.region_id}")) is not None]
    reasons = [u for f in hits if (u := unsteady(f)) is not None]
    return Side(
        label=t.label,
        finding_ids=[f.id for f in hits],
        call=spans[0].type if spans else None,
        display=_where(spans),
        value=hits[0].value if len(hits) == 1 else None,
        unsteady=reasons[0] if reasons else None,
        validation="; ".join(dict.fromkeys(validation_word(f) for f in hits)),
    )


def _measured(t: Tumour, spans: Sequence[Span]) -> float:
    """Share of the spans' length that the tumour's input segments cover."""
    covered = sum(
        max(0, min(int(float(r["end"])), s.end) - max(int(float(r["start"])), s.start) + 1)
        for r in t.bundle.tables.get("segments", [])
        for s in spans
        if str(r["chromosome"]) == s.chromosome
    )
    return min(1.0, covered / sum(s.length for s in spans))


def _share(share: float) -> str:
    """A share in whole percent; a small one never reads as none."""
    shown = display("fraction", share)
    return "less than 1%" if shown == "0%" and share > 0 else shown


def _part(share: float) -> str:
    shown = _share(share)
    return shown if shown.startswith("less") else f"only {shown}"


def _incomplete(share: float) -> bool:
    return display("fraction", share) != "100%"


def _tool_problem(t: Tumour, tool: str) -> str | None:
    r = t.results.tool_results.get(tool)
    if r is None:
        return f"{t.label}: the {tool} tool was not run"
    if r.status is not ToolStatus.OK:
        return f"{t.label}: {r.reason or r.status.value}"
    failed = _tool_level(t, tool)
    if failed is not None:
        return f"{t.label}: {failed.reason or failed.status}"
    return None


def tool_comparison(
    kind: Kind, tool: str, title: str, a: Tumour, b: Tumour, own_finding: bool = True
) -> Comparison | None:
    """One not_assessed verdict standing for a whole tool that did not run or failed in
    either tumour, so a missing tool is never read as "no events". The side that was not
    assessed has call "not_assessed" and, when `own_finding`, the tool-level finding's id
    (kept to one comparison per tool, so that finding gets exactly one verdict)."""
    problems = {t.label: p for t in (a, b) if (p := _tool_problem(t, tool))}
    if not problems:
        return None

    def side(t: Tumour) -> Side:
        if t.label not in problems:
            return Side(label=t.label)
        f = t.findings().get(tool)
        ids = [tool] if own_finding and f is not None and f.status != "ok" else []
        return Side(label=t.label, finding_ids=ids, call="not_assessed", display="not assessed")

    return Comparison(
        kind=kind,
        key=f"{TOOL_KEY}{tool}",
        title=title,
        a=side(a),
        b=side(b),
        verdict="not_assessed",
        event=False,
        reason="; ".join(problems.values()),
    )


def _region_comparisons(a: Tumour, b: Tumour, overlap: float) -> list[Comparison]:
    spans_a = [span_of(r) for r in a.bundle.tables.get("regions", [])]
    spans_b = [span_of(r) for r in b.bundle.tables.get("regions", [])]
    matches = match_regions(spans_a, spans_b, overlap)
    if not matches:
        # The finding itself is counted once, under genes (the same tool makes both).
        whole = tool_comparison(
            "region", REGION_TOOL, "Regions (gene_cn tool)", a, b, own_finding=False
        )
        return [whole] if whole is not None else []
    problems = [p for p in (_tool_problem(a, REGION_TOOL), _tool_problem(b, REGION_TOOL)) if p]
    fa = next((f for f in a.findings().values() if f.tool == REGION_TOOL), None)
    fb = next((f for f in b.findings().values() if f.tool == REGION_TOOL), None)
    why = (
        incomparable(fa, fb, a.results.onca_version, b.results.onca_version)
        if fa is not None and fb is not None
        else None
    )
    return [_region_comparison(a, b, m, overlap, "; ".join(problems), why) for m in matches]


def _region_comparison(
    a: Tumour, b: Tumour, m: RegionMatch, overlap: float, problem: str, why: str | None
) -> Comparison:
    side_a, side_b = _region_side(a, m.a), _region_side(b, m.b)
    first = (m.a or m.b)[0]
    spans = [*m.a, *m.b]
    key = (
        f"{first.type}-chr{first.chromosome}:"
        f"{min(s.start for s in spans)}-{max(s.end for s in spans)}"
    )
    title = f"{first.type.replace('_', ' ').capitalize()} region {_where(m.a or m.b)}"

    def result(
        verdict: Verdict,
        reason: str,
        event: bool,
        confidence: Confidence | None = None,
        only_in: str | None = None,
    ) -> Comparison:
        return Comparison(
            kind="region",
            key=key,
            title=title,
            a=side_a,
            b=side_b,
            verdict=verdict,
            reason=reason,
            event=event,
            confidence=confidence,
            only_in=only_in,
        )

    if problem:
        return result("not_assessed", problem, False)
    if why:
        return result("not_comparable", why, False)
    confidence, reason = _confidence((side_a, side_b))
    if m.verdict == "only_a" or m.verdict == "only_b":
        other = b if m.verdict == "only_a" else a
        measured = _measured(other, spans)
        if measured == 0:
            return result("not_assessed", f"{other.label}: not covered", False)
        # With less than the overlap rule's share measured, no region there could have matched.
        if measured < overlap:
            return result(
                "not_assessed",
                f"{other.label}: {_part(measured)} of this region was measured",
                False,
            )
        # The absent side has no finding to test, so this can never be a clear verdict.
        gap = (
            f"; {_part(measured)} of this region was measured there"
            if _incomplete(measured)
            else ""
        )
        if m.verdict == "only_a":
            side_b = side_b.model_copy(update={"unsteady": ABSENT_REGION + gap})
        else:
            side_a = side_a.model_copy(update={"unsteady": ABSENT_REGION + gap})
        confidence, reason = _confidence((side_a, side_b))
        only = a.label if m.verdict == "only_a" else b.label
        return result("only_in", reason, True, confidence, only)
    assert m.cover_a is not None and m.cover_b is not None
    cover = (
        f"the overlap covers {_share(m.cover_a)} of the {a.label} region(s) and "
        f"{_share(m.cover_b)} of the {b.label} region(s); "
        f"{display('fraction', overlap)} of each is needed to match"
    )
    notes = [cover]
    if m.matched_elsewhere:
        owner = b if m.a else a
        where = _where(m.matched_elsewhere)
        notes.append(f"the {owner.label} region(s) it overlaps ({where}) match another region")
    if m.verdict == "partly_overlapping":
        # A part the other tumour did not measure cannot overlap, whatever is there.
        for mine, other, side in ((a, b, m.a), (b, a, m.b)):
            if side and _incomplete(share := _measured(other, side)):
                notes.append(
                    f"{_part(share)} of the {mine.label} region(s) was measured in {other.label}"
                )
    return result(m.verdict, "; ".join(x for x in (*notes, reason) if x), True, confidence)


def _number(f: Finding | None) -> float | None:
    if f is None or f.status != "ok" or isinstance(f.value, bool):
        return None
    return float(f.value) if isinstance(f.value, int | float) else None


def _why_note(t: Tumour, f: Finding | None, tool: str) -> str:
    if f is not None:
        return f"{t.label}: {f.reason or f.status}"
    return _why_unassessed(t.label, None, _tool_level(t, tool)) or ""


def _coverage(t: Tumour, *, alleles: bool = False) -> float:
    """Share of the autosomes covered by the tumour's segments (with known alleles)."""
    length = sum(
        int(float(r["end"])) - int(float(r["start"])) + 1
        for r in t.bundle.tables.get("segments", [])
        if str(r["chromosome"]) in AUTOSOMES and not (alleles and r.get("minor_cn") in (None, ""))
    )
    return length / autosomal_length(t.results.build)


def _data(t: Tumour, tool: str, key: str) -> object:
    r = t.results.tool_results.get(tool)
    return r.data.get(key) if r is not None else None


PLOIDY_SOURCES = {"caller": "supplied with the input", "segments": "calculated from the segments"}


def _measured_unalike(key: str, a: Tumour, b: Tumour) -> list[str]:
    """Why two present values were not measured alike, so their difference need not be a
    difference between the tumours."""
    notes: list[str] = []
    if key == "ploidy":
        sa, sb = (str(_data(t, "ploidy", "ploidy_source")) for t in (a, b))
        if sa != sb:
            notes.append(
                f"{a.label}: ploidy {PLOIDY_SOURCES.get(sa, sa)}; "
                f"{b.label}: {PLOIDY_SOURCES.get(sb, sb)}"
            )
    if key == "aneuploidy_score":
        na, nb = (_data(t, "aneuploidy", "arms_called") for t in (a, b))
        if na != nb:
            notes.append(f"the score counts called arms only: {na} in {a.label}, {nb} in {b.label}")
    if key in AUTOSOMAL_VALUES:
        alleles = key == "loh_fraction"
        ca, cb = (display("fraction", _coverage(t, alleles=alleles)) for t in (a, b))
        if ca != cb:
            what = "segments with known alleles" if alleles else "segments"
            notes.append(f"{what} cover {ca} of the autosomes in {a.label} and {cb} in {b.label}")
    return notes


def _value_pair(key: str, a: Tumour, b: Tumour) -> ValuePair | None:
    fa, fb = a.findings().get(key), b.findings().get(key)
    if fa is None and fb is None:
        return None
    va, vb = _number(fa), _number(fb)
    present = fa if fa is not None else fb
    assert present is not None
    notes = [
        note
        for t, f, v in ((a, fa, va), (b, fb, vb))
        if v is None
        if (note := _why_note(t, f, present.tool))
    ]
    difference = None if va is None or vb is None else vb - va
    if fa is not None and fb is not None and va is not None and vb is not None:
        why = incomparable(fa, fb, a.results.onca_version, b.results.onca_version)
        if why:
            notes.append(f"not comparable: {why}")
            difference = None
        notes += _measured_unalike(key, a, b)
    return ValuePair(
        key=key,
        title=present.title,
        a=va,
        b=vb,
        a_display=fa.display if fa and va is not None else "not available",
        b_display=fb.display if fb and vb is not None else "not available",
        difference=difference,
        note="; ".join(notes),
        a_validation=validation_word(fa) if fa and va is not None else "",
        b_validation=validation_word(fb) if fb and vb is not None else "",
    )


def _unmeasured_tools(a: Tumour, b: Tumour, values: Sequence[ValuePair]) -> list[ValuePair]:
    """A row for each value tool (not wgd, arms or genes) that did not run or failed and has
    no value row yet, so its reason is shown rather than the value silently left out."""
    keys = {v.key for v in values}
    measured = {f.tool for t in (a, b) for k in keys if (f := t.findings().get(k)) is not None}
    tools = sorted(
        {
            f.id
            for t in (a, b)
            for f in t.findings().values()
            if f.id == f.tool and f.status != "ok" and f.tool not in VERDICT_TOOLS
        }
        - measured
        - keys
    )
    out: list[ValuePair] = []
    for tool in tools:
        notes = [p for t in (a, b) if (p := _tool_problem(t, tool))]
        title = next(f.title for t in (a, b) if (f := t.findings().get(tool)) is not None)
        out.append(
            ValuePair(
                key=tool,
                title=title,
                a=None,
                b=None,
                a_display="not available",
                b_display="not available",
                difference=None,
                note="; ".join(notes),
            )
        )
    return out


def _segment_values(t: Tumour) -> list[tuple[str, ...]]:
    """The tumour's segments as compared values (a file can hold several samples)."""
    columns = ("chromosome", "start", "end", "total_cn", "major_cn", "minor_cn")
    return [
        tuple("" if row.get(c) is None else str(row.get(c)) for c in columns)
        for row in t.bundle.tables.get("segments", [])
    ]


def _same_input(a: Tumour, b: Tumour) -> str | None:
    """A caveat when the two labels stand for one results file or one input file."""
    if a.sha256 and a.sha256 == b.sha256:
        return (
            f"{a.label} and {b.label} are the same results file, so their agreement is "
            f"{SAME_INPUT}. Check the paths."
        )
    # The hash is of the whole file, which may hold several samples: the segments must match too.
    same_file = a.results.input_sha256 and a.results.input_sha256 == b.results.input_sha256
    if same_file and _segment_values(a) == _segment_values(b):
        return (
            f"{a.label} and {b.label} were analysed from the same input file, so their agreement "
            f"is {SAME_INPUT}; any difference comes from the analysis settings or version."
        )
    return None


def _amp_cutoffs(a: Tumour, b: Tumour) -> tuple[str, str] | None:
    """Each tumour's amplification cutoff in copies when the two differ as shown, else None."""
    shown: list[str] = []
    for t in (a, b):
        ploidy = _number(t.findings().get("ploidy"))
        gene = next((f for f in t.bundle.findings if f.id.startswith("gene:")), None)
        if ploidy is None or gene is None:
            return None
        key = "gene.amp_ploidy_factor"
        factor = gene.source.params.get(key, float(PARAMS[key].default))
        shown.append(display("copy_number", factor * ploidy))
    return None if shown[0] == shown[1] else (shown[0], shown[1])


def _explain_amplification(
    a: Tumour, b: Tumour, comparisons: list[Comparison]
) -> tuple[list[Comparison], str | None]:
    """The comparisons, with both cutoffs added to the reason of each amplification called in
    one tumour only, and the caveat that goes with them. Verdicts and confidence are unchanged."""

    def one_sided(c: Comparison) -> bool:
        return c.verdict in ("only_in", "different") and (c.a.call == "amplification") != (
            c.b.call == "amplification"
        )

    cutoffs = _amp_cutoffs(a, b)
    if cutoffs is None or not any(one_sided(c) for c in comparisons):
        return comparisons, None
    ca, cb = cutoffs
    note = f"amplification needs {ca} copies in {a.label} and {cb} in {b.label}"
    out = [
        c.model_copy(update={"reason": "; ".join(x for x in (c.reason, note) if x)})
        if one_sided(c)
        else c
        for c in comparisons
    ]
    return out, (
        f"{AMP_CUTOFF_CAVEAT}: from {ca} copies in {a.label} and {cb} in {b.label}, so the same "
        "copy number can be an amplification in one and not in the other."
    )


def _caveats(a: Tumour, b: Tumour, amplification: str | None = None) -> list[str]:
    out: list[str] = []
    if (same := _same_input(a, b)) is not None:
        out.append(same)
    base_a, base_b = a.baseline(), b.baseline()
    missing = [t.label for t, base in ((a, base_a), (b, base_b)) if base is None]
    if missing:
        out.append(
            f"No baseline copy number is recorded for {' and '.join(missing)}, so the "
            "difference track is blank for this pair and the two baselines cannot be checked."
        )
    if base_a is not None and base_b is not None and base_a != base_b:
        out.append(
            f"{a.label} has a baseline of {base_a} copies and {b.label} has {base_b}: a gain "
            "or loss is measured from a different starting point in each."
        )
    wa, wb = a.findings().get("wgd"), b.findings().get("wgd")
    if wa and wb and wa.status == wb.status == "ok" and wa.call != wb.call:
        out.append(
            f"Whole-genome doubling differs ({a.label}: {wa.call}; {b.label}: {wb.call}), "
            "so the two tumours' arm and gene calls start from different genome states."
        )
    coverage = [(t, _coverage(t)) for t in (a, b)]
    low = [t.label for t, share in coverage if share < LOW_COVERAGE]
    if low:
        shown = " and ".join(
            f"{display('fraction', s)} of the autosomes in {t.label}" for t, s in coverage
        )
        out.append(
            f"Segments cover {shown}: genome-wide calls and values describe only the measured part."
        )
    if amplification is not None:
        out.append(amplification)
    return [*out, SEGMENTED_CAVEAT, PURITY_CAVEAT, ARM_BASELINE_CAVEAT, LOH_CAVEAT]


def _own_quality(qc: QCVerdict) -> str:
    """One tumour's verdict with the checks that did not run on it."""
    word, missing = level_word(qc), unchecked_titles(qc)
    if word == "not checked" or not missing:
        return word
    return f"{word}, not checked: {', '.join(missing)}"


def _quality(a: Tumour, b: Tumour) -> str:
    """The pair's input-quality line: the worse verdict with each tumour's own, or which
    tumour has no quality checks."""
    qa, qb = a.results.qc, b.results.qc
    worse = worse_verdict(qa, qb)
    if qa is None and qb is None:
        return f"Input quality for this pair: {QUALITY_NOT_RUN_TEXT} for {a.label} and {b.label}"
    if worse is None:
        known, known_q = (a, qa) if qa is not None else (b, qb)
        missing = b if qa is not None else a
        assert known_q is not None
        line = (
            f"Input quality for this pair: {QUALITY_NOT_RUN_TEXT} for {missing.label} "
            f"({known.label}: {_own_quality(known_q)})"
        )
        return f"{line}. {not_run_line()}"
    assert qa is not None and qb is not None
    each = f"{a.label}: {_own_quality(qa)}; {b.label}: {_own_quality(qb)}"
    # A pass says nothing for a tumour on which no check ran.
    unchecked = worse == "passes" and "not checked" in (level_word(qa), level_word(qb))
    word = "not checked" if unchecked else _WORDS[worse]
    return f"Input quality for this pair: {word} ({each}). {not_run_line()}"


_WORDS = {"passes": "passes", "passes_with_warnings": "passes with warnings", "fails": "fails"}


def compare_pair(a: Tumour, b: Tumour, region_overlap: float) -> Pair:
    fa, fb = a.findings(), b.findings()
    va, vb = a.results.onca_version, b.results.onca_version
    comparisons = [
        compare_calls(
            "wgd",
            "wgd",
            "Whole-genome doubling",
            fa.get("wgd"),
            fb.get("wgd"),
            a.label,
            b.label,
            va,
            vb,
        )
    ]
    whole_arms = tool_comparison("arm", "aneuploidy", "Arms (aneuploidy tool)", a, b)
    comparisons += [whole_arms] if whole_arms is not None else []
    for arm in sorted(_keys(a, b, "arm:"), key=_arm_order):
        comparisons.append(
            compare_calls(
                "arm",
                arm,
                f"Arm {arm}",
                fa.get(f"arm:{arm}"),
                fb.get(f"arm:{arm}"),
                a.label,
                b.label,
                va,
                vb,
                _tool_level(a, "aneuploidy"),
                _tool_level(b, "aneuploidy"),
            )
        )
    whole_genes = tool_comparison("gene", REGION_TOOL, "Genes (gene_cn tool)", a, b)
    comparisons += [whole_genes] if whole_genes is not None else []
    panel = panel_mismatch(a, b)
    for gene in sorted(_keys(a, b, "gene:")):
        comparisons.append(
            compare_calls(
                "gene",
                gene,
                gene,
                fa.get(f"gene:{gene}"),
                fb.get(f"gene:{gene}"),
                a.label,
                b.label,
                va,
                vb,
                _tool_level(a, "gene_cn"),
                _tool_level(b, "gene_cn"),
                panel,
            )
        )
    comparisons += _region_comparisons(a, b, region_overlap)
    comparisons, amplification = _explain_amplification(a, b, comparisons)
    cin = sorted(
        {i for t in (a, b) for i in t.findings() if i.startswith("cin:")},
        key=lambda i: (len(i), i),
    )
    values = [v for key in (*VALUE_IDS, *cin) if (v := _value_pair(key, a, b)) is not None]
    values += _unmeasured_tools(a, b, values)
    return Pair(
        a=a.label,
        b=b.label,
        caveats=_caveats(a, b, amplification),
        comparisons=comparisons,
        values=values,
        quality=_quality(a, b),
    )
