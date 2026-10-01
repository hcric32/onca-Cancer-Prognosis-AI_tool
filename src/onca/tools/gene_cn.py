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
from itertools import groupby
from operator import attrgetter

from onca.annotation import gene_panel, panel_version
from onca.models import CopyNumberSegment, InputField, TumourProfile
from onca.tools.aneuploidy import overlap
from onca.tools.base import Param, ToolOutput
from onca.tools.genome_state import ploidy_and_baseline

DEEP_DELETION_CN = 0.5
AMP_PLOIDY_FACTOR = 2.0
STATE_CODE = {"deep_deletion": -2, "loss": -1, "neutral": 0, "gain": 1, "amplification": 2}

SEX_CHROMOSOMES = frozenset({"X", "Y"})
SHOWN_GENES = 8  # genes named in the summary; the full lists are in data


def _gain_loss_neutral(cn: float, baseline: int, sex_chrom: bool) -> str:
    """Gain/loss/neutral (or "not_assessed" on X/Y) -- never amplification or deep_deletion.

    Amplification and deep deletion are whole-gene calls derived from the individual
    overlapping segments (see run()), never from a weighted average: averaging can push a
    heterogeneous gene's mean over a threshold that no single segment actually crosses.
    This helper is only ever used once those two whole-gene calls have been ruled out.
    """
    if sex_chrom:
        return "not_assessed"
    if cn >= baseline + 0.5:
        return "gain"
    if cn <= baseline - 0.5:
        return "loss"
    return "neutral"


def _classify(cn: float, ploidy: float, baseline: int, sex_chrom: bool) -> str:
    """Per-segment copy-number state, used only for the `partial` heterogeneity flag.

    Unlike the whole-gene call in run(), this looks at a single segment's own copy number,
    so it may legitimately call "amplification" or "deep_deletion" for one segment even
    when the gene as a whole does not qualify (that divergence is exactly what makes the
    gene `partial`).
    """
    if cn < DEEP_DELETION_CN:
        return "deep_deletion"
    if cn >= AMP_PLOIDY_FACTOR * ploidy:
        return "amplification"
    return _gain_loss_neutral(cn, baseline, sex_chrom)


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
        segs_by_chrom = _group_by_chromosome(profile.segments)
        genes: dict[str, dict[str, object]] = {}
        amplified: list[str] = []
        deep: list[str] = []
        uncovered: list[str] = []
        for g in gene_panel(profile.build):
            sex_chrom = g.chromosome in SEX_CHROMOSOMES
            hits: list[tuple[CopyNumberSegment, int]] = []
            for s in segs_by_chrom.get(g.chromosome, ()):
                if s.start > g.end:
                    break  # sorted by start: no later segment can overlap either
                ov = overlap(s.start, s.end, g.start, g.end)
                if ov > 0:
                    hits.append((s, ov))
            if not hits:
                genes[g.gene] = {
                    "state": "not_covered",
                    "copy_number": None,
                    "role": g.role,
                    "partial": False,
                }
                uncovered.append(g.gene)
                continue
            weighted = sum(s.total_cn * ov for s, ov in hits) / sum(ov for _, ov in hits)
            per_seg = {_classify(s.total_cn, ploidy, baseline, sex_chrom) for s, _ in hits}
            if any(s.total_cn < DEEP_DELETION_CN for s, _ in hits):
                state = "deep_deletion"
            elif min(s.total_cn for s, _ in hits) >= AMP_PLOIDY_FACTOR * ploidy:
                state = "amplification"
            else:
                state = _gain_loss_neutral(weighted, baseline, sex_chrom)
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
        return ToolOutput(
            data={
                "panel_version": panel_version(),
                "genes": genes,
                "amplified": amplified,
                "deep_deleted": deep,
                "not_covered": uncovered,
            },
            summary=_summary(genes, amplified, deep, len(genes)),
            qc_flags=["genes_not_covered"] if uncovered else [],
        )


def _group_by_chromosome(
    segments: tuple[CopyNumberSegment, ...],
) -> dict[str, list[CopyNumberSegment]]:
    """Segments grouped by chromosome, each list sorted by start.

    Lets run() scan only the segments on a gene's own chromosome, and break out of that
    scan as soon as a segment's start passes the gene's end -- important at panel scale
    (620 genes) across a large reference cohort.
    """
    ordered = sorted(segments, key=attrgetter("chromosome", "start"))
    return {chrom: list(group) for chrom, group in groupby(ordered, key=attrgetter("chromosome"))}


def _summary(genes: dict[str, dict[str, object]], amp: list[str], deep: list[str], n: int) -> str:
    """At most SHOWN_GENES genes: tumour-suppressor deep deletions and oncogene amplifications
    are picked first; the rest are counted and left to data.amplified / data.deep_deleted."""
    if not amp and not deep:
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
    return "; ".join(parts) + more + "."
