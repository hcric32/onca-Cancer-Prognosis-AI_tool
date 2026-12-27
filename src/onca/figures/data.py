"""Figure data: tidy plotting tables built only from results.json and the evidence bundle
(figures spec §3-§4). No plotting library is imported here; charts.py draws these tables."""

from __future__ import annotations

import re
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Literal

from onca.analysis import params_from_results
from onca.evidence.bundle import EvidenceError, read_bundle
from onca.evidence.explain import validation_word
from onca.evidence.model import EvidenceBundle, Finding
from onca.evolution.reading import EvolutionReading
from onca.figures.options import Options
from onca.genome import GenomeBuild, chromosome_length, to_ucsc
from onca.params import PARAMS, value
from onca.precision import display
from onca.qc import verdict_line
from onca.results import AnalysisResults, read_results
from onca.subclonal.evidence import SubclonalEvidence
from onca.tools.base import ToolStatus
from onca.type_panel import load_type_panel
from onca.type_panel_compute import TypePanel
from onca.type_panel_display import panel_unavailable
from onca.validation_wording import NO_LABEL, short_label

FigureErrorKind = Literal[
    "missing",
    "mismatch",
    "damaged",
    "outdated",
    "results",
    "zoom",
    "folder",
    "comparison",
    "stale",
    "cap",
]
REBUILD_HINT = "Run `onca evidence build <results.json> --input <segments file>` to rebuild them."


class FigureError(Exception):
    def __init__(self, kind: FigureErrorKind, message: str) -> None:
        super().__init__(message)
        self.kind: FigureErrorKind = kind


@contextmanager
def _reading_cells() -> Iterator[None]:
    """Bundle cells are strings: a cell that will not convert means damaged evidence."""
    try:
        yield
    except (ValueError, KeyError, TypeError) as exc:
        raise FigureError(
            "damaged",
            f"the evidence files look damaged ({type(exc).__name__}: {exc}). {REBUILD_HINT}",
        ) from exc


@dataclass(frozen=True)
class FigureInput:
    results: AnalysisResults
    bundle: EvidenceBundle


def load_figure_input(results_path: Path) -> FigureInput:
    try:
        results = read_results(results_path)
    except (OSError, ValueError) as exc:  # pydantic's ValidationError is a ValueError
        raise FigureError(
            "results", f"Cannot read {results_path.name} ({exc}). Re-run `onca analyse`."
        ) from exc
    try:
        bundle = read_bundle(results_path.parent / "evidence", results_path)
    except EvidenceError as exc:
        raise FigureError(exc.kind, str(exc)) from exc
    return FigureInput(results, bundle)


def _num(x: object) -> float | None:
    if x is None or x == "":
        return None
    return float(x)  # type: ignore[arg-type]


def _flag(x: object) -> bool | None:
    if x is None or x == "":
        return None
    if isinstance(x, bool):
        return x
    return str(x).strip().lower() == "true"


@dataclass(frozen=True)
class AxisChrom:
    chromosome: str
    offset: int
    length: int
    band: int


def genome_axis(build: GenomeBuild, chromosomes: Sequence[str]) -> list[AxisChrom]:
    """Chromosomes end to end, in the given (canonical) order; offsets are 0-based bp."""
    out: list[AxisChrom] = []
    offset = 0
    for i, c in enumerate(chromosomes):
        n = chromosome_length(build, c)
        out.append(AxisChrom(c, offset, n, i % 2))
        offset += n
    return out


def _findings(inp: FigureInput) -> dict[str, Finding]:
    return {f.id: f for f in inp.bundle.findings}


def _param(inp: FigureInput, key: str) -> tuple[float, bool]:
    """(value used, whether it was a custom value)."""
    overrides = params_from_results(inp.results).get(PARAMS[key].tool, {})
    return value(overrides, key), key in overrides


@dataclass(frozen=True)
class Cutoffs:
    ploidy: float | None
    baseline: int | None
    gain: float | None
    loss: float | None
    amplification: float | None
    deep: float


def cutoffs(inp: FigureInput) -> Cutoffs:
    ploidy_f = _findings(inp).get("ploidy")
    ploidy = _num(ploidy_f.value) if ploidy_f and ploidy_f.status == "ok" else None
    segs = inp.bundle.tables.get("segments", [])
    base_raw = _num(segs[0]["baseline"]) if segs else None
    baseline = int(base_raw) if base_raw is not None else None
    deep, _ = _param(inp, "gene.deep_deletion_cn")
    factor, _ = _param(inp, "gene.amp_ploidy_factor")
    gain_off, _ = _param(inp, "arm.gain_offset")
    loss_off, _ = _param(inp, "arm.loss_offset")
    return Cutoffs(
        ploidy=ploidy,
        baseline=baseline,
        gain=None if baseline is None else baseline + gain_off,
        loss=None if baseline is None else baseline - loss_off,
        amplification=None if ploidy is None else factor * ploidy,
        deep=deep,
    )


NOT_ASSESSED_CHROMOSOMES = frozenset({"X", "Y"})


def colour_rule(reference_lines: bool) -> str:
    """How segments are coloured; names the dashed lines only when they are drawn."""
    lines = " (the dashed lines)" if reference_lines else ""
    return (
        "Segment colours: gain at or above baseline + the arm gain offset, loss at or below "
        f"baseline - the arm loss offset{lines}; amplification at or above the "
        "amplification cutoff; deep deletion below the deep-deletion cutoff; gain and loss not "
        "assessed on chromosomes X and Y because the patient's sex is unknown."
    )


CLASSES = ["amplification", "gain", "neutral", "loss", "deep_deletion", "not_assessed"]
CLASS_WORDS = [
    "amplification",
    "gain",
    "neutral",
    "loss",
    "deep deletion",
    "not assessed (X/Y, sex unknown)",
]
CLASS_WORD = dict(zip(CLASSES, CLASS_WORDS, strict=True))


def _class(total: float, chromosome: str, cut: Cutoffs) -> str:
    """Colour class by the same cutoffs as the reference lines (see colour_rule)."""
    if total < cut.deep:
        return "deep_deletion"
    if cut.amplification is not None and total >= cut.amplification:
        return "amplification"
    if chromosome in NOT_ASSESSED_CHROMOSOMES:
        return "not_assessed"
    if cut.gain is not None and total >= cut.gain:
        return "gain"
    if cut.loss is not None and total <= cut.loss:
        return "loss"
    return "neutral"


def _where(chrom: str, start: int, end: int) -> str:
    return f"chr{chrom}:{display('coordinate', start)}-{display('coordinate', end)}"


def segment_rows(inp: FigureInput, opts: Options) -> list[dict[str, Any]]:
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    axis = {a.chromosome: a for a in genome_axis(inp.results.build, chroms)}
    cap = float(opts["fig.cn_cap"])  # type: ignore[arg-type]
    cut = cutoffs(inp)
    rows: list[dict[str, Any]] = []
    for r in inp.bundle.tables.get("segments", []):
        a = axis.get(str(r["chromosome"]))
        total = _num(r["total_cn"])
        if a is None or total is None:
            continue
        start, end = int(float(r["start"])), int(float(r["end"]))
        major, minor = _num(r["major_cn"]), _num(r["minor_cn"])
        rows.append(
            {
                "segment_id": str(r["segment_id"]),
                "chromosome": a.chromosome,
                "start": start,
                "end": end,
                "x": a.offset + start - 1,
                "x2": a.offset + end,
                "total_cn": total,
                "shown_cn": min(total, cap),
                "capped": total > cap,
                "major_cn": major,
                "minor_cn": minor,
                "shown_major": None if major is None else min(major, cap),
                "shown_minor": None if minor is None else min(minor, cap),
                "major_text": "" if major is None else display("copy_number", major),
                "minor_text": "" if minor is None else display("copy_number", minor),
                "capped_major": major is not None and major > cap,
                "capped_minor": minor is not None and minor > cap,
                # A normal male has one X and one Y copy: minor 0 there is not LOH.
                "loh": _flag(r["loh"]) if a.chromosome not in NOT_ASSESSED_CHROMOSOMES else None,
                "cls": (cls := _class(total, a.chromosome, cut)),
                "state_text": CLASS_WORD[cls],
                "where": _where(a.chromosome, start, end),
                "cn_text": display("copy_number", total),
            }
        )
    return rows


def undrawn_segments_note(inp: FigureInput) -> str:
    """Says so when the input has chromosome Y, which no genome-wide figure draws."""
    present = {str(r["chromosome"]) for r in inp.bundle.tables.get("segments", [])}
    return "Chromosome Y is in the input but is not drawn here" if "Y" in present else ""


def has_allele_data(inp: FigureInput) -> bool:
    return any(_num(r["major_cn"]) is not None for r in inp.bundle.tables.get("segments", []))


def reference_lines(inp: FigureInput) -> list[dict[str, Any]]:
    cut = cutoffs(inp)
    out: list[dict[str, Any]] = []

    def add(name: str, val: float | None, label: str, *keys: str) -> None:
        if val is None:
            return
        custom = any(_param(inp, k)[1] for k in keys)
        out.append({"name": name, "value": val, "label": label + (" (custom)" if custom else "")})

    if cut.baseline is not None:
        add("baseline", cut.baseline, f"baseline {cut.baseline} copies")
        add(
            "gain",
            cut.gain,
            f"arm gain cutoff {display('copy_number', cut.gain)}",
            "arm.gain_offset",
        )
        add(
            "loss",
            cut.loss,
            f"arm loss cutoff {display('copy_number', cut.loss)}",
            "arm.loss_offset",
        )
    if cut.amplification is not None and cut.ploidy is not None:
        factor, _ = _param(inp, "gene.amp_ploidy_factor")
        add(
            "amplification",
            cut.amplification,
            f"amplification cutoff {factor:g} x ploidy = "
            f"{display('copy_number', cut.amplification)}",
            "gene.amp_ploidy_factor",
        )
    add(
        "deep_deletion",
        cut.deep,
        f"deep-deletion cutoff {display('copy_number', cut.deep)}",
        "gene.deep_deletion_cn",
    )
    return out


def finding_text(f: Finding) -> str:
    if f.status != "ok":
        return f"{f.title}: not available ({f.reason or f.status})"
    shown = f.display if not f.call or f.call in f.display else f"{f.call}, {f.display}"
    return f"{f.title}: {shown} ({validation_word(f)})"


def _call_label(f: Finding | None) -> str:
    """The label beside one call in a title or hover text."""
    return short_label(validation_word(f)) if f is not None else NO_LABEL


def header_facts(inp: FigureInput) -> dict[str, str]:
    r = inp.results
    found = _findings(inp)
    facts = {
        "sample": r.sample_label,
        "build": to_ucsc(r.build),
        "onca_version": r.onca_version,
        "custom": "custom parameters" if params_from_results(r) else "",
        "quality": verdict_line(r.qc),
    }
    for fid in ("ploidy", "wgd", "fga", "aneuploidy_score"):
        f = found.get(fid)
        facts[fid] = finding_text(f) if f else "not available"
    return facts


GENE_SELECTION: dict[str, frozenset[str]] = {
    "altered": frozenset({"amplification", "deep_deletion"}),
    "amplified": frozenset({"amplification"}),
    "deleted": frozenset({"deep_deletion"}),
    "changed": frozenset({"amplification", "deep_deletion", "gain", "loss"}),
    "none": frozenset(),
}
STATE_WORDS = {
    "amplification": "amplification",
    "deep_deletion": "deep deletion",
    "gain": "gain",
    "loss": "loss",
    "neutral": "neutral",
    "not_called": "not called",
}


@dataclass(frozen=True)
class Gap:
    message: str


EVOLUTION_GAP = "Evolution path not available: evolution path not run"


def _gap(inp: FigureInput, tool: str, what: str) -> Gap | None:
    r = inp.results.tool_results.get(tool)
    if r is None:
        return Gap(f"{what} not available: the {tool} tool was not run")
    if r.status is not ToolStatus.OK:
        return Gap(f"{what} not available: {r.reason or r.status.value}")
    return None


def _gene_word(found: dict[str, Finding], symbol: str) -> str:
    f = found.get(f"gene:{symbol}")
    return _call_label(f)


GAIN_SIGN = "+"
LOSS_SIGN = "\N{MINUS SIGN}"
ARM_TEXT_NOTE = (
    "Tile text: the share of a gained arm that is gained (+) or of a lost arm that is lost "
    f"({LOSS_SIGN}); neutral and not-called arms show no percentage (hover shows the larger share)"
)


LOW_COVERAGE_TEXT = "not called (coverage below the minimum)"


def arm_rows(inp: FigureInput) -> list[dict[str, Any]] | Gap:
    gap = _gap(inp, "aneuploidy", "arm calls")
    if gap:
        return gap
    found = _findings(inp)
    rows: list[dict[str, Any]] = []
    for r in inp.bundle.tables.get("arms", []):
        arm = str(r["arm"])
        call = str(r["call"]) or "not_called"
        gained, lost = _num(r["gained_fraction"]), _num(r["lost_fraction"])
        f = found.get(f"arm:{arm}")
        changes = f is not None and f.sensitivity.status == "changes"
        low_coverage = _num(r["margin"]) is None
        pct, tile = "", ""
        if low_coverage:
            detail = LOW_COVERAGE_TEXT
        elif call in ("gain", "loss"):
            frac = gained if call == "gain" else lost
            detail = STATE_WORDS[call]
            if frac is not None:
                pct = display("fraction", frac)
                detail += f", {pct} of the arm {'gained' if call == 'gain' else 'lost'}"
                tile = (GAIN_SIGN if call == "gain" else LOSS_SIGN) + pct
        else:
            detail = STATE_WORDS.get(call, call)
            if gained is not None or lost is not None:
                g, lo = gained or 0.0, lost or 0.0
                frac, word = (g, "gained") if g >= lo else (lo, "lost")
                pct = display("fraction", frac)
                detail += f", {pct} of the arm {word}"
        rows.append(
            {
                "arm": arm,
                "chromosome": str(r["chromosome"]),
                "side": arm[-1],
                "call": call,
                "pct": pct,
                "pct_text": tile,
                "borderline": _flag(r["borderline"]) is True,
                "changes": changes,
                "tooltip": f"Arm {arm}: {detail}"
                + (" (borderline)" if _flag(r["borderline"]) else "")
                + (" (changes under sensitivity)" if changes else ""),
            }
        )
    return rows


def region_rows(inp: FigureInput, opts: Options) -> list[dict[str, Any]] | Gap:
    gap = _gap(inp, "gene_cn", "amplified and deleted regions")
    if gap:
        return gap
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    axis = {a.chromosome: a for a in genome_axis(inp.results.build, chroms)}
    found = _findings(inp)
    rows: list[dict[str, Any]] = []
    for r in inp.bundle.tables.get("regions", []):
        a = axis.get(str(r["chromosome"]))
        if a is None:
            continue
        start, end = int(float(r["start"])), int(float(r["end"]))
        rid = str(r["region_id"])
        f = found.get(f"region:{rid}")
        word = _call_label(f)
        genes = [g for g in str(r.get("genes", "")).split(";") if g]
        rows.append(
            {
                "region_id": rid,
                "type": str(r["type"]),
                "chromosome": a.chromosome,
                "start": start,
                "end": end,
                "x": a.offset + start - 1,
                "x2": a.offset + end,
                "peak_cn": _num(r["peak_cn"]),
                "genes": ", ".join(genes) if genes else "no panel genes",
                "title": f"{STATE_WORDS.get(str(r['type']), str(r['type']))} region "
                f"{_where(a.chromosome, start, end)} ({word})",
                "label": rid,
            }
        )
    return rows


def regions_undrawn(inp: FigureInput, opts: Options) -> tuple[str, ...]:
    """The chromosome of each called region that figure 3 leaves out, one entry per region:
    chromosome Y is never drawn, and fig.chromosomes can leave out others."""
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    called = [str(r["chromosome"]) for r in inp.bundle.tables.get("regions", [])]
    return tuple(c for c in called if c not in chroms)


def gene_rows(inp: FigureInput, opts: Options) -> list[dict[str, Any]] | Gap:
    gap = _gap(inp, "gene_cn", "gene calls")
    if gap:
        return gap
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    axis = {a.chromosome: a for a in genome_axis(inp.results.build, chroms)}
    wanted = GENE_SELECTION[str(opts["fig.genes"])]
    baseline = cutoffs(inp).baseline or 2
    found = _findings(inp)
    rows: list[dict[str, Any]] = []
    for r in inp.bundle.tables.get("genes", []):
        state = str(r["state"])
        a = axis.get(str(r["chromosome"]))
        if a is None or state not in wanted:
            continue
        start, end = int(float(r["start"])), int(float(r["end"]))
        cn = _num(r["copy_number"])
        rows.append(
            {
                "symbol": str(r["symbol"]),
                "chromosome": a.chromosome,
                "start": start,
                "end": end,
                "x": a.offset + (start + end) // 2,
                "state": state,
                "copy_number": cn,
                "region_id": str(r["region_id"]) or None,
                "label": False,
                "tooltip": f"{r['symbol']}: {STATE_WORDS.get(state, state)}, "
                f"{display('copy_number', cn)} copies ({_gene_word(found, str(r['symbol']))})",
            }
        )
    limit = int(opts["fig.max_gene_labels"])  # type: ignore[call-overload]
    by_chrom: dict[str, list[dict[str, Any]]] = {}
    for g in rows:
        by_chrom.setdefault(g["chromosome"], []).append(g)
    for genes in by_chrom.values():
        genes.sort(
            key=lambda g: (
                g["state"] not in ("amplification", "deep_deletion"),
                -abs((g["copy_number"] or baseline) - baseline),
                g["symbol"],
            )
        )
        for g in genes[:limit]:
            g["label"] = True
    return rows


@dataclass(frozen=True)
class Zoom:
    kind: Literal["chromosome", "region"]
    target: str


def zoom_words(text: str) -> list[str]:
    """Split a zoom request on whitespace and ":" only: region ids contain "-"."""
    return [w for w in re.split(r"[\s:]+", text.strip()) if w]


def parse_zoom(words: Sequence[str]) -> Zoom:
    if len(words) == 2 and words[0].lower() == "region":
        return Zoom("region", words[1])
    if len(words) == 1:
        w = words[0]
        name = w[3:] if w.lower().startswith("chr") else w
        return Zoom("chromosome", name.upper() if name.lower() in ("x", "y") else name)
    raise FigureError("zoom", "Use --zoom chr<N> (e.g. chr11) or --zoom region <region id>.")


@dataclass(frozen=True)
class Window:
    chromosome: str
    start: int
    end: int
    title: str


ZOOM_LIST_LIMIT = 10


def _no_region(target: str, ids: list[str]) -> FigureError:
    if ids:
        shown = ", ".join(ids[:ZOOM_LIST_LIMIT])
        extra = len(ids) - ZOOM_LIST_LIMIT
        listing = (
            f"Region ids in this analysis: {shown}{f' and {extra} more' if extra > 0 else ''}."
        )
    else:
        listing = "This analysis has no amplified or deep-deleted regions."
    return FigureError(
        "zoom",
        f"No region called {target}. {listing} Run `onca explain <results.json> --list` "
        "to see every finding with its id.",
    )


def zoom_window(inp: FigureInput, zoom: Zoom) -> Window:
    with _reading_cells():
        return _zoom_window(inp, zoom)


def _zoom_window(inp: FigureInput, zoom: Zoom) -> Window:
    build = inp.results.build
    if zoom.kind == "chromosome":
        present = sorted(
            {str(r["chromosome"]) for r in inp.bundle.tables.get("segments", [])},
            key=lambda c: (not c.isdigit(), int(c) if c.isdigit() else 0, c),
        )
        if zoom.target not in present:
            choices = ", ".join(f"chr{c}" for c in present)
            raise FigureError(
                "zoom",
                f"chr{zoom.target} is not in this analysis. Choose one of: {choices}.",
            )
        n = chromosome_length(build, zoom.target)
        return Window(zoom.target, 1, n, f"Chromosome {zoom.target}")
    regions = {str(r["region_id"]): r for r in inp.bundle.tables.get("regions", [])}
    r = regions.get(zoom.target)
    if r is None:
        raise _no_region(zoom.target, list(regions))
    chrom, start, end = str(r["chromosome"]), int(float(r["start"])), int(float(r["end"]))
    pad = max(1_000_000, (end - start) // 2)
    n = chromosome_length(build, chrom)
    return Window(chrom, max(1, start - pad), min(n, end + pad), f"Region {zoom.target}")


def zoom_rows(inp: FigureInput, window: Window, opts: Options) -> dict[str, list[dict[str, Any]]]:
    cap = float(opts["fig.cn_cap"])  # type: ignore[arg-type]
    cut = cutoffs(inp)
    found = _findings(inp)

    def inside(r: dict[str, Any]) -> bool:
        return (
            str(r["chromosome"]) == window.chromosome
            and int(float(r["start"])) <= window.end
            and int(float(r["end"])) >= window.start
        )

    segments = []
    for r in inp.bundle.tables.get("segments", []):
        total = _num(r["total_cn"])
        if not inside(r) or total is None:
            continue
        start, end = int(float(r["start"])), int(float(r["end"]))
        segments.append(
            {
                "segment_id": str(r["segment_id"]),
                "x": max(start, window.start),
                "x2": min(end, window.end),
                "total_cn": total,
                "shown_cn": min(total, cap),
                "capped": total > cap,
                "cls": (cls := _class(total, window.chromosome, cut)),
                "state_text": CLASS_WORD[cls],
                "where": _where(window.chromosome, start, end),
                "cn_text": display("copy_number", total),
            }
        )
    genes = []
    for r in inp.bundle.tables.get("genes", []):
        if not inside(r):
            continue
        start, end = int(float(r["start"])), int(float(r["end"]))
        state = str(r["state"])
        cn = _num(r["copy_number"])
        word = _gene_word(found, str(r["symbol"]))
        genes.append(
            {
                "symbol": str(r["symbol"]),
                "x": (start + end) // 2,
                "state": state,
                "copy_number": cn,
                "label": f"{r['symbol']} ({STATE_WORDS.get(state, state)}, {word})",
                "tooltip": f"{r['symbol']} {_where(window.chromosome, start, end)}: "
                f"{STATE_WORDS.get(state, state)}, {display('copy_number', cn)} copies ({word})",
            }
        )
    regions = []
    for r in inp.bundle.tables.get("regions", []):
        if not inside(r):
            continue
        rid, kind = str(r["region_id"]), str(r["type"])
        start, end = int(float(r["start"])), int(float(r["end"]))
        f = found.get(f"region:{rid}")
        regions.append(
            {
                "region_id": rid,
                "type": kind,
                "x": max(start, window.start),
                "x2": min(end, window.end),
                "title": f"{STATE_WORDS.get(kind, kind)} region "
                f"{_where(window.chromosome, start, end)} "
                f"({_call_label(f)})",
            }
        )
    return {"segments": segments, "genes": genes, "regions": regions}


NO_CALLS_TO_LABEL = "no region or gene calls to label"


def regions_validation(inp: FigureInput) -> str:
    """The labels of figure 3's calls, taken from the region and gene findings."""
    parts: list[str] = []
    for prefix, label in (("region:", "Region calls"), ("gene:", "gene calls")):
        calls: dict[str, set[str]] = {}  # labels -> the calls it applies to
        for f in inp.bundle.findings:
            if f.id.startswith(prefix):
                calls.setdefault(validation_word(f), set()).add((f.call or "").replace("_", " "))
        if len(calls) == 1:
            parts.append(f"{label}: {next(iter(calls))}")
        elif calls:  # two words side by side would contradict each other: say which is which
            said = [f"{', '.join(sorted(c))} - {word}" for word, c in sorted(calls.items())]
            parts.append(f"{label}: {'. '.join(said)}")
    return ". ".join(parts) or NO_CALLS_TO_LABEL


@dataclass(frozen=True)
class FigureTables:
    """Everything the charts and notes draw, read from the bundle once (see figure_tables)."""

    build: GenomeBuild
    chromosomes: tuple[str, ...]
    header: dict[str, str]
    colour_rule: str
    segments: list[dict[str, Any]]
    allele_data: bool
    reference_lines: list[dict[str, Any]]
    arms: list[dict[str, Any]] | Gap
    regions: list[dict[str, Any]] | Gap
    genes: list[dict[str, Any]] | Gap
    regions_validation: str
    evolution: EvolutionReading | Gap
    window: Window | None = None
    zoom: dict[str, list[dict[str, Any]]] | None = None
    panel: TypePanel | Gap | None = None
    panel_values: dict[str, list[float]] = field(default_factory=dict)
    qc_failed: bool = False
    subclonal: SubclonalEvidence | None = None
    undrawn_segments: str = ""
    regions_undrawn: tuple[str, ...] = ()


STRIP_QUANTILES = 101  # faint ticks per measure in figure 8: every percentile of the type


def panel_table(inp: FigureInput) -> TypePanel | Gap:
    """The saved TCGA type comparison, or a gap carrying the reason there is none. Results saved
    by older versions can hold a bar for an arm covered too little to call: it is dropped here."""
    panel = inp.results.type_panel
    if panel is None:
        return Gap(str(panel_unavailable(inp.results)))
    low = {str(r["arm"]) for r in inp.bundle.tables.get("arms", []) if _num(r["margin"]) is None}
    uncalled = {"delta": None, "state": "not_called", "loh": False}
    arms = [a.model_copy(update=uncalled) if a.arm in low else a for a in panel.arms]
    return panel.model_copy(update={"arms": arms})


def panel_values(panel: TypePanel | Gap) -> dict[str, list[float]]:
    """Each panel measure's TCGA values, thinned to every percentile, for the strips. Read from
    the packaged panel only when it is the version the analysis saved; otherwise empty, so a
    saved analysis is never drawn against a different panel."""
    if isinstance(panel, Gap):
        return {}
    packaged = load_type_panel()
    dist = packaged.types.get(panel.cancer_type)
    if packaged.version != panel.panel_version or dist is None:
        return {}
    out: dict[str, list[float]] = {}
    for row in panel.rows:
        values = dist.measures.get(row.measure)
        if not values:
            continue
        last = len(values) - 1
        picks = sorted({round(i * last / (STRIP_QUANTILES - 1)) for i in range(STRIP_QUANTILES)})
        out[row.measure] = [values[i] for i in picks]
    return out


def figure_tables(inp: FigureInput, opts: Options, window: Window | None = None) -> FigureTables:
    """The one data step. Every bundle cell is read and converted here, so a cell that will
    not convert is reported as damaged evidence, while a fault in drawing stays a fault."""
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    with _reading_cells():
        return FigureTables(
            build=inp.results.build,
            chromosomes=chroms,
            header=header_facts(inp),
            colour_rule=colour_rule(bool(opts["fig.show_reference_lines"])),
            segments=segment_rows(inp, opts),
            allele_data=has_allele_data(inp),
            reference_lines=reference_lines(inp),
            arms=arm_rows(inp),
            regions=region_rows(inp, opts),
            genes=gene_rows(inp, opts),
            regions_validation=regions_validation(inp),
            evolution=inp.results.evolution or Gap(EVOLUTION_GAP),
            window=window,
            zoom=None if window is None else zoom_rows(inp, window, opts),
            panel=(panel := panel_table(inp)),
            panel_values=panel_values(panel),
            qc_failed=inp.results.qc is not None and inp.results.qc.verdict == "fails",
            subclonal=inp.results.subclonal,
            undrawn_segments=undrawn_segments_note(inp),
            regions_undrawn=regions_undrawn(inp, opts),
        )
