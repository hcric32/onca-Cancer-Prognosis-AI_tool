"""Figure data for a comparison: each tumour's own tables stacked, plus the verdicts from
comparison.json (comparison spec §6). No plotting library is imported here."""

from __future__ import annotations

import csv
import hashlib
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from onca.compare.model import Comparison, ComparisonFile
from onca.compare.output import VERDICT_WORDS, pair_quality_text, read_comparison, status_note
from onca.compare.tumourset import CompareError
from onca.figures.data import (
    REBUILD_HINT,
    FigureError,
    FigureInput,
    FigureTables,
    Gap,
    figure_tables,
    genome_axis,
    load_figure_input,
)
from onca.figures.options import PLOTTABLE, Options
from onca.genome import GenomeBuild
from onca.precision import display

RERUN = "Re-run `onca compare` to make the comparison again."
ALTERED = frozenset({"amplification", "deep_deletion"})
DIFFERING = frozenset({"only_in", "different"})
REGION_TOOL = "gene_cn"
MIXED = "differs_by_pair"  # a region or gene whose pairs gave different verdicts
# How figure 3 draws a region, by its (agreed) verdict. No verdict, or none that could be
# made, is drawn neutral, never as an overlap result.
REGION_STYLE = {
    "shared": "shared",
    "shared_split": "partial",
    "partly_overlapping": "partial",
    "only_in": "only_in",  # regions are never "different": a type change is two only-in
    MIXED: "mixed",
    "not_assessed": "neutral",
    "not_comparable": "neutral",
}


def is_comparison(path: Path) -> bool:
    """True when the file is a comparison.json rather than a tumour's results.json."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, ValueError):
        return False
    return isinstance(data, dict) and data.get("kind") == "onca-comparison"


@dataclass(frozen=True)
class ComparisonInput:
    file: ComparisonFile
    path: Path
    tumours: tuple[tuple[str, FigureInput], ...]


def load_comparison_input(path: Path, opts: Options) -> ComparisonInput:
    try:
        cf = read_comparison(path)
    except CompareError as exc:
        raise FigureError("comparison", str(exc)) from exc
    limit = int(opts["fig.max_tumours"])  # type: ignore[call-overload]
    if len(cf.tumours) > limit:
        raise FigureError(
            "cap",
            f"This comparison has {len(cf.tumours)} tumours and stacked figures draw at most "
            f"{limit} (fig.max_tumours, up to 12). The tables in {path.parent / 'tables'} "
            "hold every tumour.",
        )
    loaded: list[tuple[str, FigureInput]] = []
    for ref in cf.tumours:
        results = Path(ref.results)
        try:
            digest = hashlib.sha256(results.read_bytes()).hexdigest()
        except OSError as exc:
            raise FigureError(
                "stale",
                f"{ref.label}: its results file is no longer at {results} "
                f"({exc.strerror or exc}). {RERUN}",
            ) from exc
        if digest != ref.results_sha256:
            raise FigureError(
                "stale",
                f"{ref.label}: {results} has changed since the comparison was made; "
                "re-run `onca compare`.",
            )
        try:
            loaded.append((ref.label, load_figure_input(results)))
        except FigureError as exc:
            raise FigureError(exc.kind, f"{ref.label}: {exc}") from exc
    return ComparisonInput(cf, path, tuple(loaded))


def comparison_chromosome(text: str) -> str:
    """`--zoom` for a comparison: one chromosome, drawn for every tumour."""
    word = text.strip()
    if word.lower().startswith("region"):
        raise FigureError(
            "zoom",
            "A region id belongs to one tumour, so a comparison cannot zoom on it. "
            "Use --zoom chr<N> (e.g. chr11).",
        )
    name = word[3:] if word.lower().startswith("chr") else word
    name = name.upper()
    if name not in PLOTTABLE:
        raise FigureError("zoom", f"chr{name} cannot be drawn. Use --zoom chr1 to chr22 or chrX.")
    return name


@dataclass(frozen=True)
class ComparisonTables:
    build: GenomeBuild
    chromosomes: tuple[str, ...]
    labels: tuple[str, ...]
    baseline: str | None
    relationship: str
    onca_version: str
    caveats: list[str]
    quality: list[str]
    per_tumour: dict[str, FigureTables]
    arms: list[dict[str, Any]]
    regions: list[dict[str, Any]]
    genes: list[dict[str, Any]]
    difference: dict[str, list[dict[str, Any]]]
    regions_unassessed: dict[str, str]  # label -> why its regions were not assessed


def _verdict_text(c: Comparison) -> str:
    word = VERDICT_WORDS[c.verdict] + (f" {c.only_in}" if c.only_in else "")
    return ", ".join(x for x in (word, c.confidence, status_note(c)) if x)


def _arm_rows(cf: ComparisonFile, per: dict[str, FigureTables]) -> list[dict[str, Any]]:
    differs: set[tuple[str, str]] = set()
    notes: dict[tuple[str, str], list[str]] = {}
    for p in cf.pairs:
        for c in p.comparisons:
            if c.kind != "arm":
                continue
            for label, other in ((p.a, p.b), (p.b, p.a)):
                notes.setdefault((label, c.key), []).append(f"with {other}: {_verdict_text(c)}")
                if c.verdict in DIFFERING:
                    differs.add((label, c.key))
    rows: list[dict[str, Any]] = []
    for label, t in per.items():
        if isinstance(t.arms, Gap):
            continue
        for r in t.arms:
            key = (label, str(r["arm"]))
            rows.append(
                {
                    "label": label,
                    "arm": r["arm"],
                    "chromosome": r["chromosome"],
                    "call": r["call"],
                    "borderline": bool(r["borderline"]),
                    "differs": key in differs,
                    "tooltip": f"{label} - {r['tooltip']}"
                    + "".join(f"; {n}" for n in notes.get(key, [])),
                }
            )
    return rows


def _agreed(verdicts: list[str]) -> str:
    """The verdict every pair gave, or MIXED when the pairs disagree."""
    return verdicts[0] if len(set(verdicts)) == 1 else MIXED


def _region_rows(cf: ComparisonFile, per: dict[str, FigureTables]) -> list[dict[str, Any]]:
    # Every pair a region takes part in is kept: with three or more tumours one region can be
    # shared with one tumour and only in its own tumour against another.
    seen: dict[tuple[str, str], list[tuple[str, str, str]]] = {}
    for p in cf.pairs:
        for c in p.comparisons:
            if c.kind != "region":
                continue
            for side in (c.a, c.b):
                for fid in side.finding_ids:
                    seen.setdefault((side.label, fid.removeprefix("region:")), []).append(
                        (c.verdict, c.key, f"{p.a} and {p.b}: {_verdict_text(c)}")
                    )
    rows: list[dict[str, Any]] = []
    for label, t in per.items():
        if isinstance(t.regions, Gap):
            continue
        for r in t.regions:
            entries = seen.get((label, str(r["region_id"])), [])
            v = _agreed([e[0] for e in entries]) if entries else "not_assessed"
            text = "; ".join(e[2] for e in entries) or "not compared"
            rows.append(
                {
                    "label": label,
                    "region_id": r["region_id"],
                    "type": r["type"],
                    "x": r["x"],
                    "x2": r["x2"],
                    "mid": (r["x"] + r["x2"]) / 2,
                    "verdict": v,
                    "style": REGION_STYLE[v],
                    "match": "; ".join(dict.fromkeys(e[1] for e in entries)),
                    "tooltip": f"{label} - {r['title']}; {text}",
                }
            )
    return rows


def _regions_unassessed(
    per: dict[str, FigureTables], inputs: dict[str, FigureInput]
) -> dict[str, str]:
    """Tumours whose regions were not assessed (the gene_cn tool did not run or failed), with
    the reason, so figure 3 never reads their absence as "no regions"."""
    out: dict[str, str] = {}
    for label, t in per.items():
        if isinstance(t.regions, Gap):
            out[label] = t.regions.message
            continue
        f = next((f for f in inputs[label].bundle.findings if f.id == REGION_TOOL), None)
        if f is not None and f.status != "ok":
            out[label] = f.reason or f.status
    return out


def _gene_rows(
    cf: ComparisonFile,
    inputs: dict[str, FigureInput],
    chromosomes: tuple[str, ...],
    opts: Options,
) -> list[dict[str, Any]]:
    build = next(iter(inputs.values())).results.build
    axis = {a.chromosome: a for a in genome_axis(build, chromosomes)}
    rows: list[dict[str, Any]] = []
    by_gene: dict[tuple[str, str], dict[str, Any]] = {}
    for p in cf.pairs:
        for c in p.comparisons:
            if c.kind != "gene" or not ALTERED & {c.a.call, c.b.call}:
                continue
            for side in (c.a, c.b):
                if (side.label, c.key) in by_gene:  # drawn once; every pair's verdict kept
                    known = by_gene[(side.label, c.key)]
                    known["verdicts"].append(c.verdict)
                    known["pairs"].append(f"{p.a} and {p.b}: {_verdict_text(c)}")
                    continue
                try:
                    row = next(
                        (
                            g
                            for g in inputs[side.label].bundle.tables.get("genes", [])
                            if str(g["symbol"]) == c.key
                        ),
                        None,
                    )
                    a = axis.get(str(row["chromosome"])) if row else None
                    if row is None or a is None:
                        continue
                    mid = (int(float(row["start"])) + int(float(row["end"]))) // 2
                except (ValueError, KeyError, TypeError) as exc:
                    raise FigureError(
                        "damaged",
                        f"{side.label}: the evidence files look damaged "
                        f"({type(exc).__name__}: {exc}). {REBUILD_HINT}",
                    ) from exc
                g: dict[str, Any] = {
                    "label": side.label,
                    "symbol": c.key,
                    "chromosome": str(row["chromosome"]),
                    "show_name": False,
                    "x": a.offset + mid,
                    "state": side.call,
                    "altered": side.call in ALTERED,
                    "verdicts": [c.verdict],
                    "pairs": [f"{p.a} and {p.b}: {_verdict_text(c)}"],
                    "head": f"{side.label} - {c.key}: "
                    f"{(side.call or 'no call').replace('_', ' ')}, {side.display}",
                }
                by_gene[(side.label, c.key)] = g
                rows.append(g)
    for g in rows:
        g["verdict"] = _agreed(g.pop("verdicts"))
        g["tooltip"] = "; ".join([g.pop("head"), *g.pop("pairs")])
    # Only a gene altered in that tumour is named in its row. Names are thinned per tumour and
    # chromosome, as in the single-tumour figure; the rest stay in the hover text and notes.
    limit = int(opts["fig.max_gene_labels"])  # type: ignore[call-overload]
    groups: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for g in rows:
        if g["altered"]:
            groups.setdefault((g["label"], g["chromosome"]), []).append(g)
    for genes in groups.values():
        genes.sort(key=lambda g: g["symbol"])
        for g in genes[:limit]:
            g["show_name"] = True
    return rows


def _difference_rows(
    path: Path, build: GenomeBuild, chromosomes: tuple[str, ...], cap: float
) -> dict[str, list[dict[str, Any]]]:
    axis = {a.chromosome: a for a in genome_axis(build, chromosomes)}
    out: dict[str, list[dict[str, Any]]] = {}
    try:
        with (path.parent / "tables" / "difference.tsv").open(encoding="utf-8", newline="") as fh:
            raw = list(csv.DictReader(fh, delimiter="\t"))
    except (OSError, csv.Error, UnicodeDecodeError) as exc:
        raise FigureError(
            "comparison", f"Cannot read the comparison's difference table ({exc}). {RERUN}"
        ) from exc
    try:
        for r in raw:
            if None in r or None in r.values():
                raise ValueError("a row has the wrong number of columns")
            a = axis.get(r["chromosome"])
            if a is None or r["difference"] == "":
                continue
            start, end, diff = int(r["start"]), int(r["end"]), float(r["difference"])
            if not math.isfinite(diff):
                raise ValueError(f"difference {r['difference']!r} is not a finite number")
            where = (
                f"chr{r['chromosome']}:{display('coordinate', start)}-{display('coordinate', end)}"
            )
            out.setdefault(f"{r['a']} vs {r['b']}", []).append(
                {
                    "x": a.offset + start - 1,
                    "x2": a.offset + end,
                    "mid": a.offset + (start - 1 + end) / 2,
                    "difference": diff,
                    "shown": max(-cap, min(cap, diff)),
                    "capped": abs(diff) > cap,
                    "diff_text": f"{diff:+g}",
                    "sign": "higher" if diff > 0 else "lower" if diff < 0 else "equal",
                    "where": where,
                    "text": f"{r['b']} is {abs(diff):g} copies "
                    f"{'higher' if diff > 0 else 'lower'} than {r['a']}, each relative to its "
                    "own baseline"
                    if diff
                    else f"{r['a']} and {r['b']} are equal relative to their baselines",
                }
            )
    except (KeyError, ValueError, TypeError) as exc:
        raise FigureError(
            "comparison", f"The comparison's difference table looks damaged ({exc}). {RERUN}"
        ) from exc
    return out


def comparison_tables(inp: ComparisonInput, opts: Options) -> ComparisonTables:
    chroms = opts["fig.chromosomes"]
    assert isinstance(chroms, tuple)
    per: dict[str, FigureTables] = {}
    for label, fi in inp.tumours:
        try:
            per[label] = figure_tables(fi, opts)
        except FigureError as exc:
            raise FigureError(exc.kind, f"{label}: {exc}") from exc
    inputs = dict(inp.tumours)
    build = inp.tumours[0][1].results.build
    caveats: list[str] = []
    for p in inp.file.pairs:
        for c in p.caveats:
            if c not in caveats:
                caveats.append(c)
    several = len(inp.file.pairs) > 1
    quality = [
        f"{p.a} and {p.b}: {pair_quality_text(p)}" if several else pair_quality_text(p)
        for p in inp.file.pairs
    ]
    return ComparisonTables(
        build=build,
        chromosomes=chroms,
        labels=tuple(label for label, _ in inp.tumours),
        baseline=inp.file.baseline,
        relationship=inp.file.relationship,
        onca_version=inp.file.onca_version,
        caveats=caveats,
        quality=quality,
        per_tumour=per,
        arms=_arm_rows(inp.file, per),
        regions=_region_rows(inp.file, per),
        genes=_gene_rows(inp.file, inputs, chroms, opts),
        # Without a baseline the track is drawn only for exactly two tumours (spec §6).
        difference=_difference_rows(inp.path, build, chroms, float(opts["fig.cn_cap"]))  # type: ignore[arg-type]
        if inp.file.baseline is not None or len(inp.tumours) == 2
        else {},
        regions_unassessed=_regions_unassessed(per, inputs),
    )
