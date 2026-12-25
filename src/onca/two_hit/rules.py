"""One answer per tumour suppressor from copy number and mutations (design sections 6-7)."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Literal

from onca.annotation import PanelGene, gene_panel
from onca.evidence.segments import segment_id
from onca.evolution.paths import wilson
from onca.genome import AUTOSOMES
from onca.ingest.annotated import AnnotatedMutation, AnnotatedSet
from onca.models import CopyNumberSegment, TumourProfile
from onca.qc import QCVerdict
from onca.tools.aneuploidy import overlap
from onca.two_hit.model import (
    Answer,
    CantTell,
    CopyState,
    GeneTwoHit,
    MutationEvent,
    TwoHitBlock,
)

# Below this many copies a copy is gone. Fixed: it does not follow the user's deep-deletion cutoff.
GONE_CN = 0.5
EVENT_GAP = 10  # bases; callers can split one event into rows this close
# Halfway between "one of two copies" and "both".
MIN_SHARE_HIGH = 0.75


def _segments_over(
    profile: TumourProfile, chromosome: str, start: int, end: int
) -> list[tuple[int, CopyNumberSegment]]:
    """(input index, segment) of every segment overlapping the span, by position."""
    hits = [
        (i, s)
        for i, s in enumerate(profile.segments)
        if s.chromosome == chromosome and overlap(s.start, s.end, start, end) > 0
    ]
    return sorted(hits, key=lambda hit: hit[1].start)


def _is_loh(s: CopyNumberSegment) -> bool:
    return s.minor_cn is not None and s.minor_cn < GONE_CN and s.total_cn >= GONE_CN


def _covers(segs: Sequence[CopyNumberSegment], gene: PanelGene) -> bool:
    # Input segments never overlap each other, so their overlaps with the gene can be added up.
    covered = sum(overlap(s.start, s.end, gene.start, gene.end) for s in segs)
    return covered == gene.end - gene.start + 1


def copy_state(profile: TumourProfile, gene: PanelGene) -> CopyState:
    segs = [s for _, s in _segments_over(profile, gene.chromosome, gene.start, gene.end)]
    whole = _covers(segs, gene)
    gone = [s.total_cn < GONE_CN for s in segs]
    if any(gone):
        return "deleted" if whole and all(gone) else "partly_deleted"
    if any(_is_loh(s) for s in segs):
        return "copy_lost" if profile.has_allele_specific else "unknown"
    if whole and all(s.minor_cn is not None for s in segs):
        return "no_copy_lost"
    return "unknown"


def mutated_copy_share(
    alt: int, ref: int, purity: float, total_cn: float
) -> tuple[float, float, float]:
    """(share of the tumour's copies that are mutated, its upper and lower 95% Wilson limits).

    Assumes two copies in normal cells. Not capped at 1."""
    tumour = purity * total_cn
    scale = (tumour + 2 * (1 - purity)) / tumour
    reads = alt + ref
    low, high = wilson(alt, reads)
    return alt / reads * scale, high * scale, low * scale


def _is_counted(row: AnnotatedMutation) -> bool:
    return row.label != "uncertain"


def _reads(row: AnnotatedMutation) -> int:
    if row.alt_count is None or row.ref_count is None:
        return 0
    return row.alt_count + row.ref_count


def _segment_at(
    profile: TumourProfile, gene: PanelGene, row: AnnotatedMutation
) -> CopyNumberSegment | None:
    """The segment at the row; in the flank, the one at the nearest gene end."""
    at = min(max(row.position, gene.start), gene.end)
    hits = _segments_over(profile, gene.chromosome, at, at)
    return hits[0][1] if hits else None


def _in_loh(profile: TumourProfile, gene: PanelGene, row: AnnotatedMutation) -> bool:
    segment = _segment_at(profile, gene, row)
    return profile.has_allele_specific and segment is not None and _is_loh(segment)


def _share(
    profile: TumourProfile, gene: PanelGene, rows: Sequence[AnnotatedMutation]
) -> tuple[float, float, float] | tuple[None, None, None]:
    """The mutated-copy estimate from the row with most reads."""
    # On X, normal cells have one or two copies and Onca does not know which.
    if profile.purity is None or gene.chromosome not in AUTOSOMES:
        return None, None, None
    best = max(rows, key=_reads)
    segment = _segment_at(profile, gene, best)
    if best.alt_count is None or best.ref_count is None or _reads(best) == 0:
        return None, None, None
    if segment is None or segment.total_cn < GONE_CN:
        return None, None, None
    return mutated_copy_share(best.alt_count, best.ref_count, profile.purity, segment.total_cn)


def _events(
    profile: TumourProfile, gene: PanelGene, mutations: Sequence[AnnotatedMutation]
) -> list[MutationEvent]:
    groups: list[list[AnnotatedMutation]] = []
    reach = 0  # furthest end of the current group
    for row in sorted(mutations, key=lambda m: (m.position, m.end)):
        if groups and row.position <= reach + EVENT_GAP:
            groups[-1].append(row)
            reach = max(reach, row.end)
        else:
            groups.append([row])
            reach = row.end
    events = []
    for rows in groups:
        counted = [r for r in rows if _is_counted(r)]
        candidates = counted or rows
        in_loh = [r for r in candidates if _in_loh(profile, gene, r)]
        share, high, low = _share(profile, gene, (counted and in_loh) or candidates)
        events.append(
            MutationEvent(
                rows=rows,
                counted=bool(counted),
                in_loh=bool(in_loh),
                mutated_share=share,
                mutated_share_high=high,
                mutated_share_low=low,
            )
        )
    return events


def _both_hit(
    state: CopyState, counted: Sequence[MutationEvent]
) -> Literal["two_hits", "likely", "possible"] | None:
    """Answers 1-3 of design section 7, taking `counted` as the damaging mutations."""
    if state == "deleted":
        return "two_hits"
    if state == "partly_deleted":
        return "likely"
    if state == "copy_lost" and counted:
        on_every_copy = any(
            e.in_loh and (e.mutated_share_high is None or e.mutated_share_high >= MIN_SHARE_HIGH)
            for e in counted
        )
        return "likely" if on_every_copy else "possible"
    return "possible" if len(counted) >= 2 else None


def _answer(
    gene: PanelGene,
    state: CopyState,
    events: Sequence[MutationEvent],
    annotated: AnnotatedSet | None,
    assay: str,
    qc: QCVerdict | None,
) -> tuple[Answer, CantTell | None]:
    if gene.chromosome not in AUTOSOMES:
        return "cant_tell", "chromosome_x"
    counted = [e for e in events if e.counted]
    if (answer := _both_hit(state, counted)) is not None:
        return answer, None
    if _both_hit(state, events) is not None:  # if every uncertain change were damaging
        return "uncertain", None
    if state == "unknown":
        return "cant_tell", "copy_number_unknown"
    if annotated is None:
        return "cant_tell", "no_mutation_file"
    if not annotated.usable:
        return "cant_tell", annotated.reason or "no_annotation"
    unreadable = annotated.unreadable_genes
    covered = annotated.genes_seen | annotated.filtered_hits | unreadable
    if assay == "panel" and gene.gene not in covered:
        return "cant_tell", "panel_may_not_cover"
    if gene.gene in unreadable:  # it may be the second hit
        return "cant_tell", "unreadable_mutation"
    if state == "copy_lost" or counted:
        return "one_hit", None
    if qc is not None and qc.verdict == "fails":
        return "cant_tell", "input_quality"
    return "no_hit", None


def compute_two_hit(
    profile: TumourProfile, annotated: AnnotatedSet | None, assay: str, qc: QCVerdict | None
) -> TwoHitBlock:
    """The answer for every tumour suppressor in the panel."""
    usable = annotated is not None and annotated.usable
    by_gene: dict[str, list[AnnotatedMutation]] = {}
    for m in annotated.mutations if annotated is not None and usable else ():
        by_gene.setdefault(m.gene, []).append(m)
    genes = []
    for gene in gene_panel(profile.build):
        if gene.role != "tumour_suppressor":
            continue
        hits = _segments_over(profile, gene.chromosome, gene.start, gene.end)
        state = copy_state(profile, gene)
        # Where a copy is lost, "copies left" describes that part, not the rest of the gene.
        lost = [s for _, s in hits if state == "copy_lost" and _is_loh(s)]
        events = _events(profile, gene, by_gene.get(gene.gene, []))
        answer, reason = _answer(gene, state, events, annotated, assay, qc)
        genes.append(
            GeneTwoHit(
                gene=gene.gene,
                answer=answer,
                reason=reason,
                copy_state=state,
                loh_whole_gene=_covers(lost, gene) if state == "copy_lost" else None,
                copies_left=min((s.total_cn for s in lost or [s for _, s in hits]), default=None),
                segment_ids=[segment_id(i) for i, _ in hits],
                segment_cn=[(s.total_cn, s.minor_cn) for _, s in hits],
                events=events,
                filtered_hit=annotated is not None and gene.gene in annotated.filtered_hits,
                unreadable_mutation=annotated is not None
                and gene.gene in annotated.unreadable_genes,
            )
        )
    file_reason: CantTell | None = None
    if annotated is None:
        file_reason = "no_mutation_file"
    elif not annotated.usable:
        file_reason = annotated.reason or "no_annotation"
    return TwoHitBlock(
        state="with_mutations" if usable else "without_mutations",
        assay=assay if assay in ("wgs", "exome", "panel") else "not_stated",
        file_reason=file_reason,
        genes=genes,
    )
