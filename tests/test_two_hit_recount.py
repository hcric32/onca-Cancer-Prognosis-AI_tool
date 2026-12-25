"""Hand-worked cases for the independent two-hit recount.

Expected answers come from sections 5-7 of the two-hit design, never from Onca's own code.
The made-up gene AAA spans 1:100000-200000 and has the old name OLDA.
"""

from __future__ import annotations

import importlib.util
import time
from pathlib import Path

import pandas as pd
import pytest

_PATH = Path(__file__).resolve().parents[1] / "scripts" / "validation" / "two_hit_recount.py"
_SPEC = importlib.util.spec_from_file_location("two_hit_recount", _PATH)
assert _SPEC is not None and _SPEC.loader is not None
thr = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(thr)

GENES = pd.DataFrame(
    [
        ("AAA", "1", 100_000, 200_000, ["OLDA", "SHARED"]),
        ("BBB", "2", 100_000, 200_000, ["SHARED"]),
        ("XXX", "X", 100_000, 200_000, []),
    ],
    columns=["gene", "chromosome", "start", "end", "aliases"],
)

INTACT = [("1", 1, 1_000_000, 2.0, 1.0)]
LOH = [("1", 1, 1_000_000, 1.0, 0.0)]
LOH_TWO = [("1", 1, 1_000_000, 2.0, 0.0)]
DELETED = [("1", 1, 1_000_000, 0.0, 0.0)]
NO_ALLELES = [("1", 1, 1_000_000, 2.0, None)]
# A long stretch elsewhere with known alleles, so one gene's gap does not reach the 80% limit.
ELSEWHERE = ("9", 1, 100_000_000, 2.0, 1.0)


def row(cls: str = "Nonsense_Mutation", start: object = 150_000, **over: object) -> dict:
    out: dict[str, object] = {
        "Hugo_Symbol": "AAA",
        "Chromosome": "1",
        "Start_Position": str(start),
        "End_Position": str(start),
        "Variant_Classification": cls,
        "FILTER": "PASS",
        "CLIN_SIG": "",
        "hotspot": "",
        "t_ref_count": "10",
        "t_alt_count": "90",
    }
    out.update(over)
    return out


OTHER = row("Silent", 5_000, Hugo_Symbol="ZZZ", Chromosome="7")  # keeps the file from being empty


def answers(
    rows: list[dict], segs: list[tuple], purity: float | None = 0.8, **options: bool
) -> dict[str, str]:
    maf = pd.DataFrame([OTHER, *rows])
    segments = pd.DataFrame(segs, columns=["chromosome", "start", "end", "total", "minor"])
    out = thr.recount(maf, segments, purity, GENES, **options)
    assert list(out.columns) == ["gene", "answer"]
    assert list(out["gene"]) == ["AAA", "BBB", "XXX"]
    return dict(zip(out["gene"], out["answer"], strict=True))


def aaa(rows: list[dict], segs: list[tuple], purity: float | None = 0.8, **options: bool) -> str:
    return answers(rows, segs, purity, **options)["AAA"]


# --- each row of the answer table ---------------------------------------------------------


def test_row1_deleted():
    assert aaa([], DELETED) == "two_hits"


def test_row2_partly_deleted():
    segs = [("1", 1, 150_000, 0.0, 0.0), ("1", 150_001, 1_000_000, 2.0, 1.0)]
    assert aaa([], segs) == "likely"


def test_row2_copy_lost_and_breaking_mutation():
    assert aaa([row()], LOH) == "likely"


def test_row3_mutation_outside_the_loh():
    segs = [("1", 1, 140_000, 1.0, 0.0), ("1", 140_001, 1_000_000, 2.0, 1.0)]
    assert aaa([row(start=150_000)], segs) == "possible"
    assert aaa([row(start=140_000)], segs) == "likely"


def test_row3_some_copies_look_normal():
    # Design's example: purity 80%, two copies left, 40% of reads -> one of two is mutated.
    assert aaa([row(t_ref_count="60", t_alt_count="40")], LOH_TWO) == "possible"
    assert aaa([row(t_ref_count="20", t_alt_count="80")], LOH_TWO) == "likely"


@pytest.mark.parametrize("segs", [INTACT, NO_ALLELES, []])
def test_row3_two_counted_mutations(segs):
    assert aaa([row(start=120_000), row(start=150_000)], segs) == "possible"


def test_row4_uncertain():
    missense = row("Missense_Mutation")
    assert aaa([missense], LOH) == "uncertain"
    assert aaa([missense, row(start=120_000)], INTACT) == "uncertain"
    assert aaa([missense, row("Missense_Mutation", 120_000)], INTACT) == "uncertain"


def test_row5_unknown_copy_number():
    assert aaa([], []) == "cant_tell"
    assert aaa([], NO_ALLELES) == "cant_tell"
    assert aaa([row()], NO_ALLELES) == "cant_tell"  # one hit seen, the other unknown


def test_row6_one_hit():
    assert aaa([], LOH) == "one_hit"
    assert aaa([row()], INTACT) == "one_hit"


def test_row7_no_hit():
    assert aaa([], INTACT) == "no_hit"
    assert aaa([row("Missense_Mutation")], INTACT) == "no_hit"  # a lone uncertain change


def test_failed_input_check_changes_only_no_hit():
    assert aaa([], INTACT, input_fails=True) == "cant_tell"
    assert aaa([row("Missense_Mutation")], INTACT, input_fails=True) == "cant_tell"
    assert aaa([row()], INTACT, input_fails=True) == "one_hit"
    assert aaa([], LOH, input_fails=True) == "one_hit"
    assert aaa([row()], LOH, input_fails=True) == "likely"
    assert aaa([], DELETED, input_fails=True) == "two_hits"


# --- which mutations count ----------------------------------------------------------------


@pytest.mark.parametrize(
    "cls",
    [
        "Nonsense_Mutation",
        "Frame_Shift_Del",
        "Frame_Shift_Ins",
        "Splice_Site",
        "Translation_Start_Site",
    ],
)
def test_each_breaking_class_counts(cls):
    assert aaa([row(cls)], LOH) == "likely"


@pytest.mark.parametrize(
    "cls", ["Missense_Mutation", "In_Frame_Del", "In_Frame_Ins", "Nonstop_Mutation"]
)
def test_label_classes(cls):
    assert aaa([row(cls)], LOH) == "uncertain"
    assert aaa([row(cls, hotspot="Y")], LOH) == "likely"
    assert aaa([row(cls, CLIN_SIG="pathogenic")], LOH) == "likely"


@pytest.mark.parametrize(
    "cls",
    [
        "Silent",
        "Intron",
        "3'UTR",
        "5'UTR",
        "3'Flank",
        "5'Flank",
        "IGR",
        "RNA",
        "lincRNA",
        "Splice_Region",
    ],
)
def test_other_known_classes_are_ignored(cls):
    assert aaa([row(cls, hotspot="Y", CLIN_SIG="pathogenic")], LOH) == "one_hit"
    assert aaa([row(cls)], INTACT) == "no_hit"


@pytest.mark.parametrize("cls", ["Mystery_Effect", "Targeted_Region", "", None])
def test_unknown_effect_word_is_cant_tell(cls):
    assert aaa([row(cls)], INTACT) == "cant_tell"
    assert aaa([row(cls)], LOH) == "cant_tell"
    assert aaa([row(cls), row(start=120_000)], LOH) == "likely"  # answers 1-4 come first


@pytest.mark.parametrize(
    ("clin_sig", "hotspot", "expected"),
    [
        ("Pathogenic/Likely_pathogenic", "", "likely"),
        ("not_provided&likely_pathogenic", "", "likely"),
        ("conflicting_interpretations_of_pathogenicity", "", "uncertain"),
        ("conflicting_interpretations_of_pathogenicity", "Y", "uncertain"),
        ("pathogenic,benign", "Y", "uncertain"),
        ("pathogenic;likely_benign", "", "uncertain"),
        ("uncertain_significance,pathogenic", "", "uncertain"),
        ("uncertain_significance,pathogenic", "Y", "likely"),
        ("uncertain_significance", "", "uncertain"),
        ("", "N", "uncertain"),
    ],
)
def test_trusted_labels_on_missense(clin_sig, hotspot, expected):
    rows = [row("Missense_Mutation", CLIN_SIG=clin_sig, hotspot=hotspot)]
    assert aaa(rows, LOH) == expected


@pytest.mark.parametrize(
    ("clin_sig", "expected"),
    [
        ("benign", "uncertain"),
        ("likely_benign,benign", "uncertain"),
        ("benign,uncertain_significance", "likely"),
        ("conflicting_interpretations_of_pathogenicity", "likely"),
    ],
)
def test_clinvar_on_breaking_mutations(clin_sig, expected):
    assert aaa([row(CLIN_SIG=clin_sig)], LOH) == expected


def test_sift_and_polyphen_never_matter():
    rows = [row("Missense_Mutation", SIFT="deleterious(0)", PolyPhen="probably_damaging(1)")]
    assert aaa(rows, LOH) == "uncertain"


# --- names and positions ------------------------------------------------------------------


def test_old_name_inside_and_outside_the_gene():
    assert aaa([row(Hugo_Symbol="OLDA")], LOH) == "likely"
    assert aaa([row(Hugo_Symbol="OLDA", start=900_000)], INTACT) == "cant_tell"
    assert aaa([row("Silent", 900_000, Hugo_Symbol="OLDA")], INTACT) == "no_hit"
    assert aaa([row(Hugo_Symbol="OLDA", Chromosome="3")], INTACT) == "no_hit"


def test_letter_case_is_free_for_panel_names_only():
    assert aaa([row(Hugo_Symbol="aAa")], LOH) == "likely"
    assert aaa([row(Hugo_Symbol="olda")], LOH) == "one_hit"


@pytest.mark.parametrize(
    "name", ["", None, ".", "Unknown", "ENSG00000141510", "ENSG00000141510.12"]
)
def test_row_without_a_gene_symbol_inside_the_gene(name):
    assert aaa([row(Hugo_Symbol=name)], INTACT) == "cant_tell"
    assert aaa([row("Missense_Mutation", 200_000, Hugo_Symbol=name)], INTACT) == "cant_tell"
    assert aaa([row(Hugo_Symbol=name, start=200_001)], INTACT) == "no_hit"  # no 5 kb flank here
    assert aaa([row(Hugo_Symbol=name, Chromosome="3")], INTACT) == "no_hit"
    assert aaa([row(Hugo_Symbol=name, FILTER="wga")], INTACT) == "no_hit"
    assert aaa([row("Intron", Hugo_Symbol=name)], INTACT) == "no_hit"


def test_shared_old_name_is_settled_by_position():
    segs = [*INTACT, ("2", 1, 1_000_000, 2.0, 1.0)]
    got = answers([row(Hugo_Symbol="SHARED", Chromosome="chr2")], segs)
    assert (got["AAA"], got["BBB"]) == ("no_hit", "one_hit")


def test_other_gene_name_inside_the_span_is_not_used():
    assert aaa([row(Hugo_Symbol="ZZZ")], LOH) == "one_hit"


@pytest.mark.parametrize(
    ("start", "expected"),
    [(95_000, "likely"), (94_999, "cant_tell"), (205_000, "likely"), (205_001, "cant_tell")],
)
def test_flank_is_5_kb_inclusive(start, expected):
    assert aaa([row(start=start)], LOH) == expected


def test_any_part_of_the_mutation_in_the_span_is_enough():
    def deletion(end: object, ref: str = "") -> dict:
        return row("Frame_Shift_Del", 94_990, End_Position=str(end), Reference_Allele=ref)

    assert aaa([deletion(95_000)], LOH) == "likely"
    assert aaa([deletion(94_999)], LOH) == "cant_tell"
    # A missing or impossible end comes from the reference allele: 94990 + 11 - 1 = 95000.
    for end in ["", "x", 94_000]:
        assert aaa([deletion(end, "A" * 11)], LOH) == "likely"
        assert aaa([deletion(end, "A" * 10)], LOH) == "cant_tell"
        assert aaa([deletion(end, "-")], LOH) == "cant_tell"


def test_flank_takes_the_state_of_the_nearest_gene_end():
    # LOH starts at base 98000, so the row at 96000 itself has both copies.
    segs = [("1", 1, 97_999, 2.0, 1.0), ("1", 98_000, 1_000_000, 1.0, 0.0)]
    assert aaa([row(start=96_000)], segs) == "likely"
    # LOH only outside the gene is no loss for the gene.
    segs = [("1", 1, 99_999, 1.0, 0.0), ("1", 100_000, 1_000_000, 2.0, 1.0)]
    assert aaa([row(start=96_000)], segs) == "one_hit"


def test_wrong_chromosome_and_missing_position():
    assert aaa([row(Chromosome="3")], INTACT) == "cant_tell"
    assert aaa([row(start="")], INTACT) == "cant_tell"
    assert aaa([row("Silent", 900_000)], INTACT) == "no_hit"  # ignored wherever it lies


# --- filters ------------------------------------------------------------------------------


@pytest.mark.parametrize("value", ["PASS", ".", "", "NA", None, float("nan")])
def test_passing_filter_values(value):
    assert aaa([row(FILTER=value)], LOH) == "likely"


@pytest.mark.parametrize("value", ["wga", "PASS;oxog", "common_variant"])
def test_filtered_rows_are_not_used(value):
    assert aaa([row(FILTER=value)], LOH) == "one_hit"
    assert aaa([row("Mystery_Effect", FILTER=value)], INTACT) == "no_hit"


def test_no_passing_row_at_all():
    segs = pd.DataFrame(INTACT, columns=["chromosome", "start", "end", "total", "minor"])
    filtered = pd.DataFrame([row(FILTER="wga")])
    assert set(thr.recount(filtered, segs, 0.8, GENES)["answer"]) == {"cant_tell"}
    assert set(thr.recount(filtered.iloc[:0], segs, 0.8, GENES)["answer"]) == {"cant_tell"}
    gone = segs.assign(total=0.0, minor=0.0)
    assert thr.recount(filtered, gone, 0.8, GENES)["answer"].iloc[0] == "two_hits"


def test_missing_columns():
    segs = pd.DataFrame(LOH, columns=["chromosome", "start", "end", "total", "minor"])
    maf = pd.DataFrame([row()])
    optional = ["FILTER", "CLIN_SIG", "hotspot", "t_ref_count", "t_alt_count", "End_Position"]
    assert thr.recount(maf.drop(columns=optional), segs, 0.8, GENES)["answer"].iloc[0] == "likely"
    for needed in ["Hugo_Symbol", "Variant_Classification"]:
        out = thr.recount(maf.drop(columns=needed), segs, 0.8, GENES)
        assert out["answer"].iloc[0] == "cant_tell"
    no_minor = thr.recount(maf, segs.drop(columns="minor"), 0.8, GENES)
    assert no_minor["answer"].iloc[0] == "cant_tell"


# --- read counts and the remaining-copies test --------------------------------------------


def test_no_alternate_reads_means_the_row_is_not_used():
    assert aaa([row(t_ref_count="50", t_alt_count="0")], LOH) == "one_hit"


def test_rows_that_cannot_be_placed_or_judged_need_no_reads():
    none = {"t_ref_count": "50", "t_alt_count": "0"}
    assert aaa([row(start=900_000, **none)], INTACT) == "cant_tell"
    assert aaa([row("Mystery_Effect", **none)], INTACT) == "cant_tell"
    assert aaa([row(Hugo_Symbol="", **none)], INTACT) == "cant_tell"


@pytest.mark.parametrize(
    ("ref", "alt"), [("0", "0"), ("", ""), ("60", ""), ("", "40"), ("x", "40"), ("-5", "40")]
)
def test_unknown_reads_keep_the_row_untested(ref, alt):
    assert aaa([row(t_ref_count=ref, t_alt_count=alt)], LOH_TWO) == "likely"


@pytest.mark.parametrize("purity", [None, float("nan"), 0.0])
def test_unknown_purity_is_not_tested(purity):
    assert aaa([row(t_ref_count="60", t_alt_count="40")], LOH_TWO, purity) == "likely"


def test_remaining_copies_cutoff():
    # Purity 1: m / T = f. Upper Wilson ends at n = 100: 66 -> 0.7454, 67 -> 0.7544.
    assert thr.wilson_upper(66, 100) == pytest.approx(0.7454, abs=1e-4)
    assert thr.wilson_upper(67, 100) == pytest.approx(0.7544, abs=1e-4)
    assert aaa([row(t_ref_count="34", t_alt_count="66")], LOH_TWO, 1.0) == "possible"
    assert aaa([row(t_ref_count="33", t_alt_count="67")], LOH_TWO, 1.0) == "likely"


def test_exactly_at_the_remaining_copies_cutoff(monkeypatch):
    # The nearest neat case, 12546 of 16875, would reach 0.75 exactly with z = 1.96; with the
    # exact z (1.959964) its upper end is about 0.0000001 below.
    assert 0.7499998 < thr.wilson_upper(12_546, 16_875) < 0.75
    assert aaa([row(t_ref_count="4329", t_alt_count="12546")], LOH_TWO, 1.0) == "possible"
    # So the cutoff itself is tested with the upper end set by hand. "Below 0.75" excludes 0.75.
    monkeypatch.setattr(thr, "wilson_upper", lambda hits, n: 0.75)
    assert aaa([row()], LOH_TWO, 1.0) == "likely"
    monkeypatch.setattr(thr, "wilson_upper", lambda hits, n: 0.7499)
    assert aaa([row()], LOH_TWO, 1.0) == "possible"


def test_normal_cells_are_allowed_for():
    # p = 0.5, T = 1: m / T = f x 1.5 / 0.5 = 3f. 20 of 100 -> upper 0.2888 x 3 = 0.867.
    assert aaa([row(t_ref_count="80", t_alt_count="20")], LOH, 0.5) == "likely"
    # 10 of 100 -> upper 0.1744 x 3 = 0.523.
    assert aaa([row(t_ref_count="90", t_alt_count="10")], LOH, 0.5) == "possible"


# --- several mutations in one gene --------------------------------------------------------


def test_rows_within_ten_bases_are_one_event():
    assert aaa([row(start=150_000), row(start=150_010)], INTACT) == "one_hit"
    assert aaa([row(start=150_000), row(start=150_011)], INTACT) == "possible"


def test_distance_is_from_the_furthest_end_so_far():
    long = row("Frame_Shift_Del", 150_000, End_Position="150050")
    inner = row(start=150_020)
    assert aaa([row(start=150_060), inner, long], INTACT) == "one_hit"
    assert aaa([row(start=150_061), inner, long], INTACT) == "possible"


def test_an_event_is_counted_if_any_row_is():
    assert aaa([row("Missense_Mutation", 150_000), row(start=150_005)], LOH) == "likely"
    # One event cannot be two hits, whatever its rows are.
    assert aaa([row("Missense_Mutation", 150_000), row(start=150_005)], INTACT) == "one_hit"


def test_ignored_rows_do_not_bridge_two_events():
    rows = [row(start=150_000), row("Silent", 150_008), row(start=150_016)]
    assert aaa(rows, INTACT) == "possible"


def test_estimate_uses_the_counted_row_with_most_reads():
    deep_low = row(start=150_000, t_ref_count="600", t_alt_count="400")
    shallow_high = row(start=150_005, t_ref_count="5", t_alt_count="95")
    assert aaa([deep_low, shallow_high], LOH_TWO) == "possible"
    uncertain_low = row("Missense_Mutation", 150_000, t_ref_count="600", t_alt_count="400")
    assert aaa([uncertain_low, shallow_high], LOH_TWO) == "likely"


def test_estimate_prefers_rows_inside_the_loh():
    segs = [("1", 1, 150_002, 2.0, 0.0), ("1", 150_003, 1_000_000, 2.0, 1.0)]
    inside = row(start=150_000, t_ref_count="60", t_alt_count="40")
    outside = row(start=150_005, t_ref_count="50", t_alt_count="950")
    assert aaa([inside, outside], segs) == "possible"


def test_event_lies_in_the_loh_only_by_its_counted_rows():
    segs = [("1", 1, 150_002, 1.0, 0.0), ("1", 150_003, 1_000_000, 2.0, 1.0)]
    rows = [row("Missense_Mutation", 150_000), row(start=150_005)]
    assert aaa(rows, segs) == "possible"


def test_one_good_event_is_enough():
    low = row(start=120_000, t_ref_count="90", t_alt_count="10")
    assert aaa([low, row(start=150_000)], LOH_TWO) == "likely"
    assert aaa([low], LOH_TWO) == "possible"


# --- copy-number states -------------------------------------------------------------------


@pytest.mark.parametrize(
    ("total", "minor", "expected"),
    [
        (0.49, 0.0, "two_hits"),
        (0.5, 0.0, "one_hit"),  # not deleted, and LOH
        (0.49, None, "two_hits"),
        (2.0, 0.49, "one_hit"),
        (2.0, 0.5, "no_hit"),
        (1.0, None, "cant_tell"),  # a total near 1 without alleles stays unknown
        (None, None, "cant_tell"),
    ],
)
def test_half_copy_cutoffs(total, minor, expected):
    assert aaa([], [("1", 1, 1_000_000, total, minor)]) == expected


def test_partly_lost_gene():
    segs = [("1", 1, 100_000, 1.0, 0.0), ("1", 100_001, 1_000_000, 2.0, 1.0)]
    assert aaa([], segs) == "one_hit"  # one base is part of the gene
    segs = [("1", 1, 99_999, 1.0, 0.0), ("1", 100_000, 1_000_000, 2.0, 1.0)]
    assert aaa([], segs) == "no_hit"


def test_gaps():
    gap = [("1", 1, 140_000, 2.0, 1.0), ("1", 140_002, 1_000_000, 2.0, 1.0), ELSEWHERE]
    assert aaa([], gap) == "cant_tell"
    touching = [("1", 1, 140_000, 2.0, 1.0), ("1", 140_001, 1_000_000, 2.0, 1.0)]
    assert aaa([], touching) == "no_hit"
    assert aaa([], [("1", 100_000, 200_000, 2.0, 1.0)]) == "no_hit"
    assert aaa([], [("1", 100_001, 200_000, 2.0, 1.0)]) == "cant_tell"
    # Loss seen beside a gap still wins, because the first matching row wins.
    assert aaa([], [("1", 1, 140_000, 1.0, 0.0), ELSEWHERE]) == "one_hit"
    assert aaa([], [("1", 1, 140_000, 0.0, 0.0), ELSEWHERE]) == "likely"
    # A mutation in the gap is not inside the LOH.
    assert aaa([row()], [("1", 1, 140_000, 1.0, 0.0), ELSEWHERE]) == "possible"


def test_eighty_percent_known_alleles():
    at = [("1", 1, 800_000, 1.0, 0.0), ("3", 1, 200_000, 2.0, None)]
    below = [("1", 1, 800_000, 1.0, 0.0), ("3", 1, 200_001, 2.0, None)]
    assert aaa([], at) == "one_hit"
    assert aaa([], below) == "cant_tell"
    assert aaa([row()], below) == "cant_tell"
    assert aaa([row(start=120_000), row()], below) == "possible"
    below_intact = [("1", 1, 800_000, 2.0, 1.0), ("3", 1, 200_001, 2.0, None)]
    assert aaa([], below_intact) == "no_hit"  # LOH is withheld, "no copy lost" is not
    assert aaa([row()], below_intact) == "one_hit"
    below_deleted = [("1", 1, 800_000, 0.0, 0.0), ("3", 1, 200_001, 2.0, None)]
    assert aaa([], below_deleted) == "two_hits"


def test_covered_genome_is_every_segment_on_chromosomes_1_to_22():
    lost = ("1", 1, 800_000, 1.0, 0.0)
    # X, Y and MT do not count, whether their alleles are known or not.
    others = [(c, 1, 100_000_000, 2.0, None) for c in ("X", "chrY", "23", "MT")]
    assert aaa([], [lost, *others]) == "one_hit"
    known_x = ("X", 1, 100_000_000, 2.0, 1.0)
    assert aaa([], [lost, ("3", 1, 200_001, 2.0, None), known_x]) == "cant_tell"
    # A segment without a total is still covered genome, with no known alleles.
    assert aaa([], [lost, ("chr22", 1, 200_000, None, None)]) == "one_hit"
    assert aaa([], [lost, ("chr22", 1, 200_001, None, None)]) == "cant_tell"


# --- chromosome X -------------------------------------------------------------------------


@pytest.mark.parametrize("name", ["X", "chrX", "23"])
@pytest.mark.parametrize(("total", "minor"), [(0.0, 0.0), (1.0, 0.0), (2.0, 1.0)])
def test_chromosome_x_is_always_cant_tell(name, total, minor):
    rows = [row(Hugo_Symbol="XXX", Chromosome=name)]
    assert answers(rows, [(name, 1, 1_000_000, total, minor)])["XXX"] == "cant_tell"


# --- size ---------------------------------------------------------------------------------


def test_fast_enough_for_the_registered_run():
    n = 196
    genes = pd.DataFrame(
        {
            "gene": [f"G{i}" for i in range(n)],
            "chromosome": [str(i % 22 + 1) for i in range(n)],
            "start": [1_000_000 * (i + 1) for i in range(n)],
            "end": [1_000_000 * (i + 1) + 50_000 for i in range(n)],
            "aliases": [[f"OLD{i}_{j}" for j in range(8)] for i in range(n)],
        }
    )
    segs = pd.DataFrame(
        [
            (str(c), k * 40_000_000 + 1, (k + 1) * 40_000_000, 2.0, float(k % 2))
            for c in range(1, 23)
            for k in range(6)
        ],
        columns=["chromosome", "start", "end", "total", "minor"],
    )
    maf = pd.DataFrame([row(Hugo_Symbol=f"G{i % 400}", start=i) for i in range(400)])
    began = time.perf_counter()
    for _ in range(20):
        assert len(thr.recount(maf, segs, 0.7, genes)) == n
    per_tumour = (time.perf_counter() - began) / 20
    assert per_tumour < 0.2  # 8,000 tumours in under half an hour, on a slow machine
