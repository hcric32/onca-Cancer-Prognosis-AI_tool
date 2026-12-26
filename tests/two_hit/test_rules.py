"""The two-hit rules: one answer per tumour suppressor (design 2026-12-25, sections 6-7)."""

from __future__ import annotations

from typing import Any

import pytest

from onca.annotation import PanelGene, gene_panel
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.ingest.annotated import AnnotatedMutation, AnnotatedSet
from onca.models import TumourProfile
from onca.qc import QCVerdict
from onca.two_hit.model import GeneTwoHit, TwoHitBlock
from onca.two_hit.rules import compute_two_hit, copy_state, mutated_copy_share
from tests.helpers import SegmentSpec, make_profile

BUILD = GenomeBuild.GRCH38
GENES = {g.gene: g for g in gene_panel(BUILD)}
TP53 = GENES["TP53"]
MIDDLE = (TP53.start + TP53.end) // 2
POS = TP53.start + 1_000

CN = tuple[float, float | None, float | None]  # total, major, minor
NORMAL: CN = (2, 1, 1)
LOH: CN = (2, 2, 0)
DELETED: CN = (0, 0, 0)
NO_ALLELES: CN = (2, None, None)


def _profile(
    *pieces: tuple[int, int, CN],
    gene: PanelGene = TP53,
    purity: float | None = 0.8,
    unknown: frozenset[str] = frozenset(),
) -> TumourProfile:
    """All autosomes at 1:1, with `pieces` cut into the gene's chromosome. Chromosomes in
    `unknown` have no alleles."""
    specs: list[SegmentSpec] = []
    chromosomes = [*AUTOSOMES, *([] if gene.chromosome in AUTOSOMES else [gene.chromosome])]
    for c in chromosomes:
        cn = NO_ALLELES if c in unknown else NORMAL
        start = 1
        for s, e, piece in pieces if c == gene.chromosome else ():
            if s > start:
                specs.append((c, start, s - 1, *cn))
            specs.append((c, s, e, *piece))
            start = e + 1
        specs.append((c, start, chromosome_length(BUILD, c), *cn))
    return make_profile(specs, purity=purity)


def _whole(cn: CN, gene: PanelGene = TP53, **kw: Any) -> TumourProfile:
    return _profile((gene.start, gene.end, cn), gene=gene, **kw)


def _halves(first: CN, second: CN) -> TumourProfile:
    return _profile((TP53.start, MIDDLE, first), (MIDDLE + 1, TP53.end, second))


def _gap(first: CN, second: CN) -> TumourProfile:
    """The gene in two halves with 100 bases between them that no segment covers."""
    whole = _halves(first, second)
    cut = [
        s.model_copy(update={"end": MIDDLE - 100}) if s.end == MIDDLE else s for s in whole.segments
    ]
    return whole.model_copy(update={"segments": tuple(cut)})


def _mut(
    position: int = POS,
    *,
    label: str = "breaking",
    alt: int | None = 80,
    ref: int | None = 20,
    end: int | None = None,
    gene: PanelGene = TP53,
) -> AnnotatedMutation:
    return AnnotatedMutation(
        gene=gene.gene,
        file_symbol=gene.gene,
        chromosome=gene.chromosome,
        position=position,
        end=position if end is None else end,
        classification="Nonsense_Mutation" if label == "breaking" else "Missense_Mutation",
        protein_change=None,
        label=label,  # type: ignore[arg-type]
        clinvar=None,
        sift=None,
        polyphen=None,
        ref_count=ref,
        alt_count=alt,
    )


def _missense(position: int = POS, **kw: Any) -> AnnotatedMutation:
    return _mut(position, label="uncertain", **kw)


def _set(*mutations: AnnotatedMutation, seen: tuple[str, ...] = (), **kw: Any) -> AnnotatedSet:
    fields: dict[str, Any] = {
        "usable": True,
        "reason": None,
        "mutations": mutations,
        "genes_seen": frozenset({*seen, *(m.gene for m in mutations)}),
        "filtered_hits": frozenset(),
        "unreadable_genes": frozenset(),
        "notes": (),
    }
    return AnnotatedSet(**(fields | kw))


def _qc(verdict: str) -> QCVerdict:
    return QCVerdict(
        verdict=verdict,  # type: ignore[arg-type]
        checks=[],
        not_run=[],
        thresholds_approved=True,
        registry_version="t",
        purity=0.8,
        deep_deletion_purity_note=False,
    )


def _block(
    profile: TumourProfile,
    annotated: AnnotatedSet | None,
    assay: str = "exome",
    qc: QCVerdict | None = None,
) -> TwoHitBlock:
    return compute_two_hit(profile, annotated, assay, qc)


def _gene(*args: Any, gene: str = "TP53", **kw: Any) -> GeneTwoHit:
    return next(g for g in _block(*args, **kw).genes if g.gene == gene)


# --- the mutated-copy estimate ---


def test_share_when_both_copies_mutated() -> None:
    assert mutated_copy_share(80, 20, 0.8, 2)[0] == pytest.approx(1.0)


def test_share_when_one_of_two_mutated() -> None:
    share, high, _ = mutated_copy_share(40, 60, 0.8, 2)
    assert share == pytest.approx(0.5) and high < 0.75


def test_few_reads_stay_undecided() -> None:
    assert mutated_copy_share(2, 3, 0.8, 2)[1] >= 0.75


def test_single_copy_left_small_subclone() -> None:
    assert mutated_copy_share(5, 95, 0.8, 1)[1] < 0.75


def test_share_high_is_the_upper_wilson_limit_on_the_same_scale() -> None:
    # Upper 95% Wilson limit of 40/100 is 0.4980; the scale here is (1.6 + 0.4) / 1.6.
    assert mutated_copy_share(40, 60, 0.8, 2)[1] == pytest.approx(0.4980 * 1.25, abs=1e-3)


def test_share_low_is_the_lower_wilson_limit_on_the_same_scale() -> None:
    # Lower 95% Wilson limit of 40/100 is 0.3094.
    assert mutated_copy_share(40, 60, 0.8, 2)[2] == pytest.approx(0.3094 * 1.25, abs=1e-3)
    event = _gene(_whole(LOH), _set(_mut(alt=40, ref=60))).events[0]
    assert event.mutated_share_low == pytest.approx(0.3094 * 1.25, abs=1e-3)
    assert _gene(_whole(LOH, purity=None), _set(_mut())).events[0].mutated_share_low is None


# --- answers from copy number ---


def test_segment_values_and_how_much_of_the_gene_lost_a_copy() -> None:
    part = _gene(_halves((3, 3, 0), NO_ALLELES), _set())
    assert part.loh_whole_gene is False
    assert part.segment_cn == [(3, 0), (2, None)] and len(part.segment_ids) == 2
    assert _gene(_halves(LOH, (3, 3, 0)), _set()).loh_whole_gene is True
    assert _gene(_gap(LOH, LOH), _set()).loh_whole_gene is False
    assert _gene(_whole(NORMAL), _set()).loh_whole_gene is None
    assert _gene(_whole(DELETED), _set()).loh_whole_gene is None


def test_deleted() -> None:
    out = _gene(_whole(DELETED), None)
    assert (out.answer, out.reason, out.copy_state) == ("two_hits", None, "deleted")
    assert out.copies_left == 0


def test_partly_deleted() -> None:
    out = _gene(_halves(DELETED, NORMAL), None)
    assert (out.answer, out.copy_state, out.copies_left) == ("likely", "partly_deleted", 0)
    assert len(out.segment_ids) == 2


def test_loh_without_a_mutation_is_one_hit() -> None:
    out = _gene(_whole(LOH), _set(seen=("TP53",)))
    assert (out.answer, out.copy_state, out.copies_left) == ("one_hit", "copy_lost", 2)


def test_copies_left_describes_the_part_that_lost_a_copy() -> None:
    out = _gene(_halves((3, 3, 0), NORMAL), _set())
    assert (out.copy_state, out.copies_left) == ("copy_lost", 3)


def test_four_copies_to_three_is_not_a_copy_lost() -> None:
    out = _gene(_whole((3, 2, 1)), _set())
    assert (out.answer, out.copy_state) == ("no_hit", "no_copy_lost")


def test_total_of_one_without_alleles_stays_unknown() -> None:
    out = _gene(_whole((1, None, None)), _set())
    assert (out.answer, out.reason) == ("cant_tell", "copy_number_unknown")
    assert out.copies_left == 1


def test_gap_inside_the_gene() -> None:
    out = _gene(_gap(NORMAL, NORMAL), _set())
    assert (out.answer, out.reason) == ("cant_tell", "copy_number_unknown")


def test_no_segment_over_the_gene() -> None:
    profile = _whole(NORMAL)
    kept = tuple(s for s in profile.segments if s.chromosome != "17")
    out = _gene(profile.model_copy(update={"segments": kept}), _set())
    assert (out.copy_state, out.copies_left, out.segment_ids) == ("unknown", None, [])


def test_alleles_known_for_too_little_of_the_genome() -> None:
    profile = _whole(LOH, unknown=frozenset({"1", "2", "3", "4"}))
    assert 0.68 < profile.allele_specific_fraction < 0.80
    out = _gene(profile, _set(_mut()))
    assert (out.answer, out.reason) == ("cant_tell", "copy_number_unknown")
    assert out.copy_state == "unknown"
    assert not out.events[0].in_loh  # no LOH is called anywhere in such a profile
    both_present = _whole(NORMAL, unknown=frozenset({"1", "2", "3", "4"}))
    assert copy_state(both_present, TP53) == "no_copy_lost"


@pytest.mark.parametrize(
    ("cn", "state"),
    [
        ((0.49, 0.49, 0), "deleted"),
        ((0.5, 0.5, 0), "copy_lost"),  # exactly 0.5 copies is not a deletion
        ((2, 1.51, 0.49), "copy_lost"),
        ((2, 1.5, 0.5), "no_copy_lost"),  # exactly 0.5 minor copies is not LOH
        ((0.4, None, None), "deleted"),  # needs no alleles
    ],
)
def test_copy_state_boundaries(cn: CN, state: str) -> None:
    assert copy_state(_whole(cn), TP53) == state


def test_rows_of_the_copy_state_table_are_tried_in_order() -> None:
    assert copy_state(_gap(DELETED, DELETED), TP53) == "partly_deleted"
    assert copy_state(_gap(LOH, NORMAL), TP53) == "copy_lost"
    assert copy_state(_halves(LOH, NO_ALLELES), TP53) == "copy_lost"
    assert copy_state(_halves(DELETED, LOH), TP53) == "partly_deleted"
    assert copy_state(_halves(NORMAL, NO_ALLELES), TP53) == "unknown"


def test_segment_ids_are_those_over_the_gene() -> None:
    profile = _whole(LOH)
    i = next(i for i, s in enumerate(profile.segments) if s.start == TP53.start)
    assert _gene(profile, None).segment_ids == [f"seg{i:05d}"]


# --- LOH with a counted mutation ---


def test_loh_and_mutation_on_every_copy() -> None:
    out = _gene(_whole(LOH), _set(_mut(alt=80, ref=20)))
    assert (out.answer, out.reason) == ("likely", None)
    event = out.events[0]
    assert event.counted and event.in_loh
    assert event.mutated_share == pytest.approx(1.0)


def test_loh_and_mutation_on_one_of_two_copies() -> None:
    out = _gene(_whole(LOH), _set(_mut(alt=40, ref=60)))
    assert out.answer == "possible"
    assert out.events[0].mutated_share == pytest.approx(0.5)


@pytest.mark.parametrize(
    ("purity", "alt", "ref"),
    [(None, 40, 60), (0.8, 0, 0), (0.8, None, None), (0.8, 40, None)],
)
def test_untested_when_purity_or_reads_are_missing(
    purity: float | None, alt: int | None, ref: int | None
) -> None:
    out = _gene(_whole(LOH, purity=purity), _set(_mut(alt=alt, ref=ref)))
    assert out.answer == "likely"
    assert out.events[0].mutated_share is None
    assert out.events[0].mutated_share_high is None


@pytest.mark.parametrize(("alt", "answer"), [(66, "possible"), (67, "likely")])
def test_upper_limit_either_side_of_the_cut(alt: int, answer: str) -> None:
    out = _gene(_whole(LOH, purity=1.0), _set(_mut(alt=alt, ref=100 - alt)))
    high = out.events[0].mutated_share_high
    assert high == pytest.approx(0.75, abs=0.01)
    assert high is not None and (high < 0.75) == (answer == "possible")
    assert out.answer == answer


def test_estimate_above_the_total_is_kept_and_likely() -> None:
    out = _gene(_whole((1, 1, 0), purity=0.5), _set(_mut(alt=95, ref=5)))
    assert out.answer == "likely"
    assert out.events[0].mutated_share == pytest.approx(2.85)


def test_mutation_outside_the_loh_part() -> None:
    out = _gene(_halves(LOH, NORMAL), _set(_mut(MIDDLE + 500)))
    assert (out.answer, out.copy_state) == ("possible", "copy_lost")
    assert not out.events[0].in_loh


def test_flank_takes_the_state_of_the_nearest_gene_end() -> None:
    # The LOH stops at the gene's own ends in both profiles.
    before, after = _mut(TP53.start - 4_000), _mut(TP53.end + 4_000)
    assert _gene(_whole(LOH), _set(before)).answer == "likely"
    assert _gene(_whole(LOH), _set(after)).answer == "likely"
    assert _gene(_halves(LOH, NORMAL), _set(before)).answer == "likely"
    assert _gene(_halves(LOH, NORMAL), _set(after)).answer == "possible"


def test_one_event_on_every_copy_is_enough() -> None:
    out = _gene(_whole(LOH), _set(_mut(alt=40, ref=60), _mut(POS + 500)))
    assert out.answer == "likely"


def test_mutation_in_a_deleted_part_has_no_estimate() -> None:
    out = _gene(_halves(DELETED, NORMAL), _set(_mut()))
    assert out.answer == "likely"
    assert out.events[0].mutated_share is None


# --- mutations without a lost copy, and events ---


@pytest.mark.parametrize(
    ("apart", "answer"), [(500, "possible"), (11, "possible"), (10, "one_hit")]
)
def test_two_breaking_mutations(apart: int, answer: str) -> None:
    assert _gene(_whole(NORMAL), _set(_mut(), _mut(POS + apart))).answer == answer


def test_counted_and_uncertain_rows_close_together_are_one_counted_event() -> None:
    out = _gene(_whole(NORMAL), _set(_mut(), _missense(POS + 10)))
    assert out.answer == "one_hit"
    assert [(e.counted, len(e.rows)) for e in out.events] == [(True, 2)]


def test_rows_are_chained_into_one_event_in_any_order() -> None:
    out = _gene(_whole(NORMAL), _set(_mut(POS + 20), _mut(POS), _mut(POS + 10)))
    assert out.answer == "one_hit"
    assert [r.position for r in out.events[0].rows] == [POS, POS + 10, POS + 20]


def test_an_event_reaches_ten_bases_past_its_furthest_end() -> None:
    long = _mut(end=POS + 40)
    joined = _gene(_whole(NORMAL), _set(long, _mut(POS + 5), _mut(POS + 50)))
    assert len(joined.events) == 1
    apart = _gene(_whole(NORMAL), _set(long, _mut(POS + 5), _mut(POS + 51)))
    assert len(apart.events) == 2


def test_estimate_uses_the_counted_row_with_most_reads() -> None:
    rows = (
        _mut(alt=8, ref=2),
        _mut(POS + 1, alt=40, ref=60),
        _missense(POS + 2, alt=800, ref=200),
    )
    out = _gene(_whole(LOH), _set(*rows))
    assert out.events[0].mutated_share == pytest.approx(0.5)
    assert out.answer == "possible"


def test_event_is_in_loh_when_any_row_is() -> None:
    out = _gene(_halves(LOH, NORMAL), _set(_mut(MIDDLE), _mut(MIDDLE + 5)))
    assert out.events[0].in_loh
    assert out.answer == "likely"


def test_uncertain_row_does_not_put_a_counted_one_in_the_loh() -> None:
    pieces = ((TP53.start, MIDDLE, LOH), (MIDDLE + 1, TP53.end, NORMAL))
    out = _gene(_profile(*pieces, purity=None), _set(_missense(MIDDLE), _mut(MIDDLE + 5)))
    assert len(out.events) == 1
    assert not out.events[0].in_loh
    assert out.answer == "possible"


@pytest.mark.parametrize(
    ("inside", "outside", "answer"),
    [((90, 10), (100, 100), "likely"), ((20, 80), (190, 10), "possible")],
)
def test_estimate_uses_the_counted_rows_in_the_loh(
    inside: tuple[int, int], outside: tuple[int, int], answer: str
) -> None:
    pieces = ((TP53.start, MIDDLE, LOH), (MIDDLE + 1, TP53.end, NORMAL))
    a = _mut(MIDDLE, alt=inside[0], ref=inside[1])
    b = _mut(MIDDLE + 5, alt=outside[0], ref=outside[1])
    out = _gene(_profile(*pieces, purity=1.0), _set(a, b))
    assert len(out.events) == 1
    assert out.events[0].mutated_share == pytest.approx(inside[0] / 100)
    assert out.answer == answer


def test_mutations_without_alleles() -> None:
    two = _gene(_whole(NO_ALLELES), _set(_mut(), _mut(POS + 500)))
    assert (two.answer, two.reason) == ("possible", None)
    one = _gene(_whole(NO_ALLELES), _set(_mut()))
    assert (one.answer, one.reason) == ("cant_tell", "copy_number_unknown")
    assert len(one.events) == 1


# --- uncertain changes ---


@pytest.mark.parametrize("alt", [80, 40])
def test_loh_and_uncertain_missense(alt: int) -> None:
    out = _gene(_whole(LOH), _set(_missense(alt=alt, ref=100 - alt)))
    assert (out.answer, out.reason) == ("uncertain", None)
    assert not out.events[0].counted
    assert out.events[0].mutated_share == pytest.approx(alt / 80)


def test_two_uncertain_missense() -> None:
    assert _gene(_whole(NORMAL), _set(_missense(), _missense(POS + 500))).answer == "uncertain"


def test_counted_and_separate_uncertain_missense() -> None:
    assert _gene(_whole(NORMAL), _set(_mut(), _missense(POS + 500))).answer == "uncertain"


def test_lone_uncertain_missense_is_kept_beside_no_hit() -> None:
    out = _gene(_whole(NORMAL), _set(_missense()))
    assert out.answer == "no_hit"
    assert len(out.events) == 1


@pytest.mark.parametrize("label", ["clinvar", "hotspot", "clinvar_and_hotspot"])
def test_trusted_labels_count(label: str) -> None:
    assert _gene(_whole(LOH), _set(_mut(label=label))).answer == "likely"


# --- can't tell ---


@pytest.mark.parametrize(
    ("fields", "reason"),
    [
        (None, "no_mutation_file"),
        ({"usable": False, "reason": "vcf"}, "vcf"),
        ({"usable": False, "reason": "no_annotation"}, "no_annotation"),
        ({"usable": False, "reason": "no_passing_rows"}, "no_passing_rows"),
    ],
)
def test_no_usable_mutation_file(fields: dict[str, Any] | None, reason: str) -> None:
    block = _block(_whole(LOH), None if fields is None else _set(**fields))
    out = next(g for g in block.genes if g.gene == "TP53")
    assert (out.answer, out.reason, out.copy_state) == ("cant_tell", reason, "copy_lost")
    assert block.state == "without_mutations"
    assert block.file_reason == reason
    assert _block(_whole(LOH), _set()).file_reason is None


def test_gene_absent_from_the_file() -> None:
    panel = _gene(_whole(NORMAL), _set(), assay="panel")
    assert (panel.answer, panel.reason) == ("cant_tell", "panel_may_not_cover")
    assert _gene(_whole(NORMAL), _set(), assay="exome").answer == "no_hit"
    assert _gene(_whole(NORMAL), _set(), assay="not_stated").answer == "no_hit"


def test_panel_gene_with_any_row_is_covered() -> None:
    assert _gene(_whole(NORMAL), _set(seen=("TP53",)), assay="panel").answer == "no_hit"
    filtered = _gene(_whole(NORMAL), _set(filtered_hits=frozenset({"TP53"})), assay="panel")
    assert filtered.answer == "no_hit"
    assert filtered.filtered_hit


def test_all_rows_filtered_still_shows_the_filtered_hit() -> None:
    fields = {"usable": False, "reason": "no_passing_rows", "filtered_hits": frozenset({"TP53"})}
    out = _gene(_whole(NORMAL), _set(**fields), assay="panel")
    assert (out.answer, out.reason) == ("cant_tell", "no_passing_rows")
    assert out.filtered_hit


UNREADABLE = frozenset({"TP53"})


@pytest.mark.parametrize("assay", ["exome", "panel"])  # an unreadable row still shows coverage
@pytest.mark.parametrize("cn", [NORMAL, LOH])
def test_unreadable_mutation_could_be_the_second_hit(cn: CN, assay: str) -> None:
    out = _gene(_whole(cn), _set(unreadable_genes=UNREADABLE), assay=assay, qc=_qc("fails"))
    assert (out.answer, out.reason) == ("cant_tell", "unreadable_mutation")
    assert out.unreadable_mutation


def test_one_counted_mutation_and_an_unreadable_one() -> None:
    out = _gene(_whole(NORMAL), _set(_mut(), unreadable_genes=UNREADABLE))
    assert (out.answer, out.reason) == ("cant_tell", "unreadable_mutation")
    assert len(out.events) == 1


def test_unreadable_mutation_does_not_change_answers_one_to_four() -> None:
    likely = _gene(_whole(LOH), _set(_mut(), unreadable_genes=UNREADABLE))
    assert (likely.answer, likely.reason, likely.unreadable_mutation) == ("likely", None, True)
    uncertain = _gene(_whole(LOH), _set(_missense(), unreadable_genes=UNREADABLE))
    assert (uncertain.answer, uncertain.unreadable_mutation) == ("uncertain", True)
    assert not _gene(_whole(LOH), _set(_mut())).unreadable_mutation


def test_failed_input_quality() -> None:
    failed = _qc("fails")
    out = _gene(_whole(NORMAL), _set(), qc=failed)
    assert (out.answer, out.reason) == ("cant_tell", "input_quality")
    assert _gene(_whole(LOH), _set(_mut()), qc=failed).answer == "likely"
    assert _gene(_whole(LOH), _set(), qc=failed).answer == "one_hit"
    assert _gene(_whole(NORMAL), _set(), qc=_qc("passes_with_warnings")).answer == "no_hit"


def test_reasons_are_tried_in_order() -> None:
    failed = _qc("fails")
    unknown = _gene(_whole(NO_ALLELES), None, assay="panel", qc=failed)
    assert unknown.reason == "copy_number_unknown"
    assert _gene(_whole(NORMAL), None, assay="panel", qc=failed).reason == "no_mutation_file"
    assert _gene(_whole(NORMAL), _set(), assay="panel", qc=failed).reason == "panel_may_not_cover"


def test_chromosome_x_is_never_answered() -> None:
    kdm6a = GENES["KDM6A"]
    deleted = _gene(_whole(DELETED, kdm6a), None, gene="KDM6A")
    assert (deleted.answer, deleted.reason) == ("cant_tell", "chromosome_x")
    assert deleted.copy_state == "deleted"
    mutation = _mut(kdm6a.start + 1_000, gene=kdm6a)
    lost = _gene(_whole(LOH, kdm6a), _set(mutation), gene="KDM6A")
    assert (lost.answer, lost.reason) == ("cant_tell", "chromosome_x")
    assert lost.copy_state == "copy_lost"
    assert lost.events[0].rows == [mutation]
    # The estimate assumes two copies in normal cells, which a man's X does not have.
    assert lost.events[0].mutated_share is None


# --- the block ---


def test_block_lists_every_suppressor_in_panel_order() -> None:
    block = _block(_whole(NORMAL), _set(_mut()), assay="wgs")
    assert [g.gene for g in block.genes] == [
        g.gene for g in gene_panel(BUILD) if g.role == "tumour_suppressor"
    ]
    assert len(block.genes) == 196
    assert (block.state, block.assay) == ("with_mutations", "wgs")
    assert [g.gene for g in block.genes if g.events] == ["TP53"]
    assert _block(_whole(NORMAL), None, assay="other").assay == "not_stated"


def test_block_survives_saving() -> None:
    block = _block(_whole(LOH), _set(_mut(), _missense(POS + 500)))
    assert TwoHitBlock.model_validate_json(block.model_dump_json()) == block
