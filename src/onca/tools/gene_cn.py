"""Gene-level copy-number states for the database-derived panel (M1a+ spec §4.2).

Chromosome X and Y genes are a special case: Onca does not know the patient's sex, and
comparing a chrX segment to the autosomal baseline would call a normal hemizygous male X
(one copy) as a "loss". So for panel genes on X or Y, only the two sex-independent calls
that do not depend on baseline ploidy -- "amplification" and "deep_deletion" -- are ever
made; anything else is reported as "not_assessed" (copy_number is still reported, and
"partial" reflects any heterogeneity across the overlapping segments).
"""

from __future__ import annotations

from collections.abc import Mapping

from onca.annotation import gene_panel, panel_version
from onca.models import CopyNumberSegment, InputField, TumourProfile
from onca.tools.aneuploidy import overlap
from onca.tools.base import Param, ToolOutput
from onca.tools.genome_state import ploidy_and_baseline

DEEP_DELETION_CN = 0.5
AMP_PLOIDY_FACTOR = 2.0
STATE_CODE = {"deep_deletion": -2, "loss": -1, "neutral": 0, "gain": 1, "amplification": 2}

SEX_CHROMOSOMES = frozenset({"X", "Y"})


def _classify(cn: float, ploidy: float, baseline: int, sex_chrom: bool) -> str:
    """Per-value copy-number state.

    Deep deletion and amplification are sex-independent (they compare against absolute
    thresholds or ploidy, never the autosomal baseline), so they apply the same way on X/Y.
    Gain/loss/neutral require the autosomal baseline and are only meaningful on autosomes;
    on X/Y they fall back to "not_assessed".
    """
    if cn < DEEP_DELETION_CN:
        return "deep_deletion"
    if cn >= AMP_PLOIDY_FACTOR * ploidy:
        return "amplification"
    if sex_chrom:
        return "not_assessed"
    if cn >= baseline + 0.5:
        return "gain"
    if cn <= baseline - 0.5:
        return "loss"
    return "neutral"


class GeneCnTool:
    name = "gene_cn"
    title = "Gene-level copy number"
    version = "1.0.0"
    citation = (
        "Onca gene panel (OncoKB + TCGA PanCanAtlas GISTIC recurrence + CIViC); deep deletion "
        "< 0.5 copies, amplification >= 2 x ploidy, GISTIC-style five-level states. Panel genes "
        "on chrX/chrY are only ever called amplification or deep_deletion (sex-independent "
        "thresholds); otherwise they are reported as not_assessed because Onca does not know "
        "the patient's sex and cannot pick an autosomal-style baseline for them."
    )
    requires = frozenset({InputField.ABSOLUTE_CN})

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        ploidy, baseline = ploidy_and_baseline(profile)
        genes: dict[str, dict[str, object]] = {}
        amplified: list[str] = []
        deep: list[str] = []
        uncovered: list[str] = []
        for g in gene_panel(profile.build):
            sex_chrom = g.chromosome in SEX_CHROMOSOMES
            hits: list[tuple[CopyNumberSegment, int]] = [
                (s, ov)
                for s in profile.segments
                if s.chromosome == g.chromosome
                and (ov := overlap(s.start, s.end, g.start, g.end)) > 0
            ]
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
                state = _classify(weighted, ploidy, baseline, sex_chrom)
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


def _summary(genes: dict[str, dict[str, object]], amp: list[str], deep: list[str], n: int) -> str:
    if not amp and not deep:
        return f"No amplifications or deep deletions were found in the {n}-gene panel."
    first = [g for g in amp if genes[g]["role"] == "oncogene"]
    first += [g for g in amp if genes[g]["role"] != "oncogene"]
    parts = [f"{g} is amplified ({genes[g]['copy_number']} copies)" for g in first]
    tsg = [g for g in deep if genes[g]["role"] == "tumour_suppressor"]
    tsg += [g for g in deep if genes[g]["role"] != "tumour_suppressor"]
    parts += [f"{g} is deeply deleted" for g in tsg]
    return "; ".join(parts) + "."
