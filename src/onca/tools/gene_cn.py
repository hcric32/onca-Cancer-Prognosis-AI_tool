"""Gene-level copy-number states for the database-derived panel (M1a+ spec §4.2).

Chromosome X and Y genes are a special case: Onca does not know the patient's sex, and
comparing a chrX segment to the autosomal baseline would call a normal hemizygous male X
(one copy) as a "loss". So for panel genes on X or Y, only the two sex-independent calls
that do not depend on baseline ploidy -- "amplification" and "deep_deletion" -- are ever
made; anything else is reported as "not_assessed" (copy_number is still reported, and
"partial" reflects any heterogeneity across the overlapping segments).

Amplification and deep deletion are whole-gene calls, not calls on the gene's weighted-
average copy number: amplification requires the gene's MINIMUM copy number across all
overlapping segments to be >= 2 x ploidy, and deep deletion requires ANY overlapping
segment to be < 0.5 copies. A gene that is heterogeneous but whose weighted average
happens to cross one of these thresholds without any single segment doing so is called
gain/loss/neutral (or not_assessed on X/Y) instead, with `partial` set to True.

Deep deletions can only be as fine as the input segments: smoothed SNP-array segmentations
(e.g. ASCAT penalty-70 TCGA segments) can miss small focal homozygous deletions, so a gene
not called deep_deletion may still carry one (final review, deep-deletion investigation).
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from itertools import groupby
from typing import Any

from onca import params as P
from onca.annotation import PanelGene, gene_panel, panel_version
from onca.evidence.model import (
    Finding,
    Pointer,
    Source,
    ToolEvidence,
    custom_note,
    make_finding,
    param_text,
)
from onca.evidence.regions import regions
from onca.evidence.segments import segment_id
from onca.models import CopyNumberSegment, InputField, TumourProfile
from onca.precision import display
from onca.tools.aneuploidy import overlap
from onca.tools.base import Param, ToolOutput
from onca.tools.genome_state import ploidy_and_baseline

# Defaults; must equal the matching PARAMS[...].default in onca.params.
DEEP_DELETION_CN = 0.5
AMP_PLOIDY_FACTOR = 2.0
STATE_CODE = {"deep_deletion": -2, "loss": -1, "neutral": 0, "gain": 1, "amplification": 2}

SEX_CHROMOSOMES = frozenset({"X", "Y"})
SHOWN_GENES = 8  # genes named in the summary; the full lists are in data


@dataclass(frozen=True)
class GeneCuts:
    gain_off: float
    loss_off: float
    deep_cn: float
    amp_factor: float


def _gain_loss_neutral(
    cn: float, baseline: int, sex_chrom: bool, gain_off: float, loss_off: float
) -> str:
    """Gain/loss/neutral (or "not_assessed" on X/Y) -- never amplification or deep_deletion.

    Amplification and deep deletion are whole-gene calls derived from the individual
    overlapping segments (see run()), never from a weighted average: averaging can push a
    heterogeneous gene's mean over a threshold that no single segment actually crosses.
    This helper is only ever used once those two whole-gene calls have been ruled out.
    """
    if sex_chrom:
        return "not_assessed"
    if cn >= baseline + gain_off:
        return "gain"
    if cn <= baseline - loss_off:
        return "loss"
    return "neutral"


def _classify(cn: float, ploidy: float, baseline: int, sex_chrom: bool, cut: GeneCuts) -> str:
    """Per-segment copy-number state, used only for the `partial` heterogeneity flag.

    Unlike the whole-gene call in run(), this looks at a single segment's own copy number,
    so it may legitimately call "amplification" or "deep_deletion" for one segment even
    when the gene as a whole does not qualify (that divergence is exactly what makes the
    gene `partial`).
    """
    if cn < cut.deep_cn:
        return "deep_deletion"
    if cn >= cut.amp_factor * ploidy:
        return "amplification"
    return _gain_loss_neutral(cn, baseline, sex_chrom, cut.gain_off, cut.loss_off)


class GeneCnTool:
    name = "gene_cn"
    title = "Gene-level copy number"
    version = "1.0.0"
    citation = (
        "Onca gene panel v1.1 (OncoKB + TCGA PanCanAtlas GISTIC recurrence + CIViC; gene spans "
        "from one gene model, GENCODE release 46 basic, on both builds -- v1.1 replaced v1's "
        "GENCODE v19 GRCh37 spans, same genes); deep deletion "
        "when any overlapping segment is < 0.5 copies, amplification when the gene's MINIMUM "
        "copy number across all overlapping segments is >= 2 x ploidy, GISTIC-style five-level "
        "states. Panel genes on chrX/chrY are only ever called amplification or deep_deletion "
        "(sex-independent thresholds); otherwise they are reported as not_assessed because Onca "
        "does not know the patient's sex and cannot pick an autosomal-style baseline for them. "
        "Deep-deletion sensitivity is limited by the input segmentation: smoothed SNP-array "
        "segments (e.g. ASCAT's penalty-70 TCGA segments) can miss small focal homozygous "
        "deletions."
    )
    requires = frozenset({InputField.ABSOLUTE_CN})

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        ploidy, baseline = ploidy_and_baseline(profile)
        cut = GeneCuts(
            gain_off=P.value(params, "gene.gain_offset"),
            loss_off=P.value(params, "gene.loss_offset"),
            deep_cn=P.value(params, "gene.deep_deletion_cn"),
            amp_factor=P.value(params, "gene.amp_ploidy_factor"),
        )
        border = P.value(params, "gene.borderline")
        segs_by_chrom = _group_by_chromosome(profile.segments)
        panel = gene_panel(profile.build)
        genes: dict[str, dict[str, object]] = {}
        amplified: list[str] = []
        deep: list[str] = []
        uncovered: list[str] = []
        rows: list[dict[str, Any]] = []
        gene_findings: list[Finding] = []
        for g in panel:
            sex_chrom = g.chromosome in SEX_CHROMOSOMES
            hits: list[tuple[int, CopyNumberSegment, int]] = []
            for i, s in segs_by_chrom.get(g.chromosome, ()):
                if s.start > g.end:
                    break  # sorted by start: no later segment can overlap either
                ov = overlap(s.start, s.end, g.start, g.end)
                if ov > 0:
                    hits.append((i, s, ov))
            row: dict[str, Any] = {
                "symbol": g.gene,
                "chromosome": g.chromosome,
                "start": g.start,
                "end": g.end,
                "role": g.role,
                "copy_number": None,
                "min_cn": None,
                "state": "not_covered",
                "partial": False,
                "margin": None,
                "borderline": None,
                "region_id": None,
            }
            rows.append(row)
            if not hits:
                genes[g.gene] = {
                    "state": "not_covered",
                    "copy_number": None,
                    "role": g.role,
                    "partial": False,
                }
                uncovered.append(g.gene)
                gene_findings.append(self._gene_finding(g, row, [], ploidy, baseline, cut, border))
                continue
            weighted = sum(s.total_cn * ov for _, s, ov in hits) / sum(ov for _, _, ov in hits)
            min_cn = min(s.total_cn for _, s, _ in hits)
            per_seg = {_classify(s.total_cn, ploidy, baseline, sex_chrom, cut) for _, s, _ in hits}
            if any(s.total_cn < cut.deep_cn for _, s, _ in hits):
                state = "deep_deletion"
            elif min_cn >= cut.amp_factor * ploidy:
                state = "amplification"
            else:
                state = _gain_loss_neutral(
                    weighted, baseline, sex_chrom, cut.gain_off, cut.loss_off
                )
            genes[g.gene] = {
                "state": state,
                "copy_number": round(weighted, 2),
                "role": g.role,
                "partial": len(per_seg) > 1,
            }
            if state == "amplification":
                amplified.append(g.gene)
            elif state == "deep_deletion":
                deep.append(g.gene)
            margin, threshold = _margin(state, weighted, min_cn, ploidy, baseline, cut)
            row.update(
                copy_number=weighted,
                min_cn=min_cn,
                state=state,
                partial=len(per_seg) > 1,
                margin=margin,
                borderline=None if margin is None else abs(margin) <= border,
            )
            seg_ids = [segment_id(i) for i, _, _ in hits]
            gene_findings.append(
                self._gene_finding(g, row, seg_ids, ploidy, baseline, cut, border, threshold)
            )
        max_gap = P.value(params, "region.max_gap")
        runs = regions(profile, ploidy, cut, panel, max_gap)
        gene_region: dict[tuple[str, str], str] = {}
        for r in runs:
            for sym in r["genes"]:
                gene_region.setdefault((sym, r["type"]), r["region_id"])
        for row in rows:
            # Only a gene in the region's own state is assigned to it; a partly overlapping
            # gene in another state keeps None (the region's genes list still names it).
            row["region_id"] = gene_region.get((row["symbol"], str(row["state"])))
        findings = gene_findings + [self._region_finding(r, ploidy, cut, max_gap) for r in runs]
        return ToolOutput(
            data={
                "panel_version": panel_version(),
                "genes": genes,
                "amplified": amplified,
                "deep_deleted": deep,
                "not_covered": uncovered,
            },
            summary=_summary(genes, amplified, deep, len(genes), len(genes) - len(uncovered)),
            qc_flags=["genes_not_covered"] if uncovered else [],
            evidence=ToolEvidence(findings=findings, genes=rows, regions=runs),
        )

    def _gene_finding(
        self,
        g: PanelGene,
        row: dict[str, Any],
        seg_ids: list[str],
        ploidy: float,
        baseline: int,
        cut: GeneCuts,
        border: float,
        threshold: float | None = None,
    ) -> Finding:
        state = str(row["state"])
        pointers = [Pointer(table="genes", key_column="symbol", keys=[g.gene])]
        if seg_ids:
            pointers.append(Pointer(table="segments", key_column="segment_id", keys=seg_ids))
        has_margin = row["margin"] is not None
        finding = make_finding(
            kind="copy_number",
            value=row["copy_number"],
            id=f"gene:{g.gene}",
            title=f"{g.gene}: {state.replace('_', ' ')}",
            tool=self.name,
            call=state,
            rule=_rule(state, ploidy, baseline, cut),
            threshold=threshold,
            margin=row["margin"],
            margin_units="copies" if has_margin else None,
            borderline=row["borderline"],
            borderline_margin=border if has_margin else None,
            evidence=pointers,
            source=Source(input_columns=["total_cn"], citation=self.citation),
        )
        if state == "not_covered":
            finding = finding.model_copy(update={"display": "not covered"})
        return finding

    def _region_finding(
        self, r: dict[str, Any], ploidy: float, cut: GeneCuts, max_gap: float
    ) -> Finding:
        kind = str(r["type"])
        merge = (
            f"neighbouring segments merged into one region across unmeasured gaps of up to "
            f"{param_text('region.max_gap', max_gap)}{custom_note('region.max_gap', max_gap)}, "
            "never across another segment or the centromere"
        )
        if kind == "amplification":
            factor = param_text("gene.amp_ploidy_factor", cut.amp_factor)
            amp_cut = display("copy_number", cut.amp_factor * ploidy)
            rule = (
                f"segments each at >= {factor} x ploidy ({amp_cut} copies)"
                f"{custom_note('gene.amp_ploidy_factor', cut.amp_factor)}; {merge}; the value "
                "is the highest copy number"
            )
        else:
            deep = param_text("gene.deep_deletion_cn", cut.deep_cn)
            rule = (
                f"segments each below {deep} copies"
                f"{custom_note('gene.deep_deletion_cn', cut.deep_cn)}; {merge}; the value is "
                "the lowest copy number"
            )
        return make_finding(
            kind="copy_number",
            value=r["peak_cn"],
            id=f"region:{r['region_id']}",
            title=(
                f"{kind.replace('_', ' ').capitalize()} region chr{r['chromosome']}:"
                f"{display('coordinate', r['start'])}-{display('coordinate', r['end'])}"
            ),
            tool=self.name,
            call=kind,
            rule=rule,
            evidence=[
                Pointer(table="regions", key_column="region_id", keys=[r["region_id"]]),
                Pointer(table="segments", key_column="segment_id", keys=list(r["segment_ids"])),
            ],
            source=Source(input_columns=["total_cn"], citation=self.citation),
        )


def _margin(
    state: str, weighted: float, min_cn: float, ploidy: float, baseline: int, cut: GeneCuts
) -> tuple[float | None, float | None]:
    """(margin, deciding cutoff) in copies; margin >= 0 when the gene is firmly in its state."""
    amp_cut = cut.amp_factor * ploidy
    gain_cut, loss_cut = baseline + cut.gain_off, baseline - cut.loss_off
    if state == "deep_deletion":
        return cut.deep_cn - min_cn, cut.deep_cn
    if state == "amplification":
        return min_cn - amp_cut, amp_cut
    if state == "gain":
        return weighted - gain_cut, gain_cut
    if state == "loss":
        return loss_cut - weighted, loss_cut
    if state == "neutral":
        above_loss, below_gain = weighted - loss_cut, gain_cut - weighted
        return (above_loss, loss_cut) if above_loss <= below_gain else (below_gain, gain_cut)
    return None, None


def _rule(state: str, ploidy: float, baseline: int, cut: GeneCuts) -> str:
    gain = param_text("gene.gain_offset", cut.gain_off)
    gain += custom_note("gene.gain_offset", cut.gain_off)
    loss = param_text("gene.loss_offset", cut.loss_off)
    loss += custom_note("gene.loss_offset", cut.loss_off)
    deep = param_text("gene.deep_deletion_cn", cut.deep_cn)
    deep += custom_note("gene.deep_deletion_cn", cut.deep_cn)
    factor = param_text("gene.amp_ploidy_factor", cut.amp_factor)
    factor += custom_note("gene.amp_ploidy_factor", cut.amp_factor)
    gain_cut = display("copy_number", baseline + cut.gain_off)
    loss_cut = display("copy_number", baseline - cut.loss_off)
    not_extreme = "and it is not amplified or deeply deleted"
    if state == "deep_deletion":
        return f"deep deletion when any overlapping segment is below {deep} copies"
    if state == "amplification":
        amp_cut = display("copy_number", cut.amp_factor * ploidy)
        return (
            "amplification when the gene's lowest overlapping copy number is >= "
            f"{factor} x ploidy ({param_text('gene.amp_ploidy_factor', cut.amp_factor)} x "
            f"{display('ploidy', ploidy)} = {amp_cut} copies)"
        )
    if state == "gain":
        return (
            f"gain when the gene's average copy number is >= baseline + {gain} "
            f"({gain_cut} copies), {not_extreme}"
        )
    if state == "loss":
        return (
            f"loss when the gene's average copy number is <= baseline - {loss} "
            f"({loss_cut} copies), {not_extreme}"
        )
    if state == "neutral":
        return (
            f"neutral when the gene's average copy number is between baseline - {loss} and "
            f"baseline + {gain} ({loss_cut} to {gain_cut} copies), {not_extreme}"
        )
    if state == "not_assessed":
        return (
            "genes on X and Y are only called amplified or deeply deleted, because the "
            "patient's sex is not known"
        )
    return "no input segment overlaps the gene"


def _group_by_chromosome(
    segments: tuple[CopyNumberSegment, ...],
) -> dict[str, list[tuple[int, CopyNumberSegment]]]:
    """(input index, segment) pairs grouped by chromosome, each list sorted by start.

    Lets run() scan only the segments on a gene's own chromosome, and break out of that
    scan as soon as a segment's start passes the gene's end -- important at panel scale
    (620 genes) across a large reference cohort.
    """
    ordered = sorted(enumerate(segments), key=lambda p: (p[1].chromosome, p[1].start))
    return {chrom: list(g) for chrom, g in groupby(ordered, key=lambda p: p[1].chromosome)}


def _summary(
    genes: dict[str, dict[str, object]], amp: list[str], deep: list[str], n: int, covered: int
) -> str:
    """At most SHOWN_GENES genes: tumour-suppressor deep deletions and oncogene amplifications
    are picked first; the rest are counted and left to data.amplified / data.deep_deleted. When
    some panel genes have no segment, the summary says how many were covered."""
    if not amp and not deep:
        if covered == 0:
            return f"None of the {n} panel genes is covered by a segment, so no gene was assessed."
        if covered < n:
            return (
                f"No amplifications or deep deletions were found in the {covered} of {n} panel "
                "genes that the segments cover."
            )
        return f"No amplifications or deep deletions were found in the {n}-gene panel."
    onc_amp = [g for g in amp if genes[g]["role"] == "oncogene"]
    tsg_del = [g for g in deep if genes[g]["role"] == "tumour_suppressor"]
    other_amp = [g for g in amp if g not in onc_amp]
    other_del = [g for g in deep if g not in tsg_del]
    shown = set((tsg_del + onc_amp + other_del + other_amp)[:SHOWN_GENES])
    parts = [
        f"{g} is amplified ({genes[g]['copy_number']} copies)"
        for g in onc_amp + other_amp
        if g in shown
    ]
    parts += [f"{g} is deeply deleted" for g in tsg_del + other_del if g in shown]
    hidden = len(amp) + len(deep) - len(shown)
    more = f"; and {hidden} more (see data.amplified / data.deep_deleted)" if hidden else ""
    note = f" The segments cover {covered} of {n} panel genes." if covered < n else ""
    return "; ".join(parts) + more + "." + note
