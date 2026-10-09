"""Figure data: tidy plotting tables built only from results.json and the evidence bundle
(figures spec §3-§4). No plotting library is imported here; charts.py draws these tables."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

from onca.analysis import params_from_results
from onca.evidence.bundle import EvidenceError, read_bundle
from onca.evidence.explain import validation_word
from onca.evidence.model import EvidenceBundle, Finding
from onca.figures.options import Options
from onca.genome import GenomeBuild, chromosome_length, to_ucsc
from onca.params import PARAMS, value
from onca.precision import display
from onca.results import AnalysisResults, read_results

FigureErrorKind = Literal["missing", "mismatch", "damaged", "results", "zoom"]


class FigureError(Exception):
    def __init__(self, kind: FigureErrorKind, message: str) -> None:
        super().__init__(message)
        self.kind: FigureErrorKind = kind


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


COLOUR_RULE = (
    "Segment colours: gain at or above baseline + the arm gain offset, loss at or below "
    "baseline - the arm loss offset (the dashed lines); amplification at or above the "
    "amplification cutoff; deep deletion below the deep-deletion cutoff; chromosome X not "
    "assessed because the patient's sex is unknown."
)


def _class(total: float, chromosome: str, cut: Cutoffs) -> str:
    """Colour class by the same cutoffs as the reference lines (see COLOUR_RULE)."""
    if total < cut.deep:
        return "deep_deletion"
    if cut.amplification is not None and total >= cut.amplification:
        return "amplification"
    if chromosome == "X":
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
                "loh": _flag(r["loh"]),
                "cls": _class(total, a.chromosome, cut),
                "where": _where(a.chromosome, start, end),
                "cn_text": display("copy_number", total),
            }
        )
    return rows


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


def header_facts(inp: FigureInput) -> dict[str, str]:
    r = inp.results
    found = _findings(inp)
    facts = {
        "sample": r.sample_label,
        "build": to_ucsc(r.build),
        "onca_version": r.onca_version,
        "custom": "custom parameters" if params_from_results(r) else "",
    }
    for fid in ("ploidy", "wgd", "fga", "aneuploidy_score"):
        f = found.get(fid)
        facts[fid] = finding_text(f) if f else "not available"
    return facts
