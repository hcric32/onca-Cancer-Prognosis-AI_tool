"""Tests for reading gene, effect and label columns from a MAF."""

from __future__ import annotations

from pathlib import Path

import pytest

from onca.annotation import gene_panel
from onca.errors import InputError
from onca.genome import GenomeBuild
from onca.ingest.annotated import AnnotatedSet, gene_aliases, label_of, read_annotated
from onca.ingest.mutations import read_mutations
from onca.two_hit.rules import compute_two_hit
from tests.helpers import make_profile

B37 = GenomeBuild.GRCH37
GENES = {g.gene: g for g in gene_panel(B37)}
SUPPRESSORS = [g for g in gene_panel(B37) if g.role == "tumour_suppressor"]
COLUMNS = (
    "Hugo_Symbol",
    "Chromosome",
    "Start_Position",
    "End_Position",
    "Variant_Classification",
    "Reference_Allele",
    "Tumor_Seq_Allele2",
    "Tumor_Sample_Barcode",
    "t_ref_count",
    "t_alt_count",
    "FILTER",
    "NCBI_Build",
    "CLIN_SIG",
    "hotspot",
    "HGVSp_Short",
    "SIFT",
    "PolyPhen",
)


def _row(gene: str, **changed: object) -> dict[str, str]:
    """A PASS nonsense change 100 bases into a panel gene, with any column changed."""
    row: dict[str, object] = {
        "Hugo_Symbol": gene,
        "Variant_Classification": "Nonsense_Mutation",
        "Reference_Allele": "C",
        "Tumor_Seq_Allele2": "T",
        "Tumor_Sample_Barcode": "T1",
        "t_ref_count": 60,
        "t_alt_count": 40,
        "FILTER": "PASS",
        "NCBI_Build": "GRCh37",
    }
    if gene in GENES:
        row |= {"Chromosome": GENES[gene].chromosome, "Start_Position": GENES[gene].start + 100}
    row |= changed
    return {c: str(row.get(c, "")) for c in COLUMNS}


def _maf(tmp_path: Path, *rows: dict[str, str], without: tuple[str, ...] = ()) -> Path:
    names = [c for c in COLUMNS if c not in without]
    lines = ["#version 2.4", "\t".join(names), *("\t".join(r[c] for c in names) for r in rows)]
    path = tmp_path / "small.maf"
    path.write_text("\n".join(lines) + "\n")
    return path


def _read(tmp_path: Path, *rows: dict[str, str]) -> AnnotatedSet:
    return read_annotated(_maf(tmp_path, *rows), None, build=B37)


@pytest.mark.parametrize(
    ("cls", "clinvar", "hotspot", "want"),
    [
        ("Nonsense_Mutation", "", "", "breaking"),
        ("Frame_Shift_Del", "conflicting_interpretations_of_pathogenicity", "", "breaking"),
        ("Splice_Site", "benign", "", "uncertain"),
        ("Nonsense_Mutation", "likely_benign;benign", "", "uncertain"),
        ("Missense_Mutation", "", "", "uncertain"),
        ("Missense_Mutation", "pathogenic/likely_pathogenic", "", "clinvar"),
        ("Missense_Mutation", "not_provided;pathogenic", "Y", "clinvar_and_hotspot"),
        ("Missense_Mutation", "", "Y", "hotspot"),
        ("Missense_Mutation", "conflicting_interpretations_of_pathogenicity", "Y", "uncertain"),
        ("Missense_Mutation", "pathogenic,benign", "Y", "uncertain"),
        ("Missense_Mutation", "pathogenic;uncertain_significance", "", "uncertain"),
        ("Missense_Mutation", "pathogenic;uncertain_significance", "Y", "hotspot"),
        ("Missense_Mutation", "Likely pathogenic", "", "clinvar"),
        ("Missense_Mutation", "Pathogenic/Likely pathogenic", "", "clinvar"),
        ("Missense_Mutation", "Pathogenic, Uncertain significance", "", "uncertain"),
        (
            "Missense_Mutation",
            "Conflicting interpretations of pathogenicity",
            "Y",
            "uncertain",
        ),
        ("Splice_Site", "Likely benign", "", "uncertain"),
        ("In_Frame_Del", "", "Y", "hotspot"),
        ("Nonstop_Mutation", "", "N", "uncertain"),
        ("Silent", "pathogenic", "Y", None),
        ("Intron", "", "", None),
    ],
)
def test_label_of(cls: str, clinvar: str, hotspot: str, want: str | None) -> None:
    assert label_of(cls, clinvar, hotspot) == want


def test_packaged_aliases_hold_the_five_genes_mc3_names_differently() -> None:
    wanted = {
        "PARK2": "PRKN",
        "MLLT4": "AFDN",
        "MRE11A": "MRE11",
        "FAM46C": "TENT5C",
        "WISP3": "CCN6",
    }
    assert wanted.items() <= gene_aliases().items()


def test_packaged_aliases_point_only_to_panel_suppressors() -> None:
    names = {g.gene for g in SUPPRESSORS}
    assert set(gene_aliases().values()) <= names
    assert not names & gene_aliases().keys()


def test_every_panel_suppressor_is_read_under_its_panel_name(tmp_path: Path) -> None:
    got = _read(tmp_path, *(_row(g.gene) for g in SUPPRESSORS))
    assert len(SUPPRESSORS) == 196
    assert {m.gene for m in got.mutations} == {g.gene for g in SUPPRESSORS} == got.genes_seen


def test_all_fields_are_read(tmp_path: Path) -> None:
    row = _row(
        "TP53",
        Chromosome="chr17",
        Variant_Classification="Missense_Mutation",
        CLIN_SIG="pathogenic",
        hotspot="Y",
        HGVSp_Short="p.X1Y",
        SIFT="deleterious(0)",
        PolyPhen=".",
    )
    got = _read(tmp_path, row)
    assert (got.usable, got.reason, got.notes) == (True, None, ())
    (m,) = got.mutations
    start = GENES["TP53"].start + 100
    assert m.model_dump() == {
        "gene": "TP53",
        "file_symbol": "TP53",
        "chromosome": "17",
        "position": start,
        "end": start,
        "classification": "Missense_Mutation",
        "protein_change": "p.X1Y",
        "label": "clinvar_and_hotspot",
        "clinvar": "pathogenic",
        "sift": "deleterious(0)",
        "polyphen": None,
        "ref_count": 60,
        "alt_count": 40,
    }


def test_indels_x_and_rows_without_counts_are_kept(tmp_path: Path) -> None:
    got = _read(
        tmp_path,
        _row(
            "RB1",
            Variant_Classification="Frame_Shift_Del",
            Reference_Allele="CAGT",
            Tumor_Seq_Allele2="-",
        ),
        _row("KDM6A"),
        _row("PTEN", t_ref_count="", t_alt_count=""),
    )
    by_gene = {m.gene: m for m in got.mutations}
    assert by_gene.keys() == {"RB1", "KDM6A", "PTEN"}
    assert by_gene["RB1"].end == by_gene["RB1"].position + 3
    assert by_gene["KDM6A"].chromosome == "X"
    assert (by_gene["PTEN"].ref_count, by_gene["PTEN"].alt_count) == (None, None)


def test_old_symbol_needs_the_position_too(tmp_path: Path) -> None:
    prkn = GENES["PRKN"]
    inside = _row("PARK2", Chromosome="6", Start_Position=prkn.start + 100)
    elsewhere = _row("PARK2", Chromosome="1", Start_Position=prkn.start + 100)
    got = _read(tmp_path, inside, elsewhere)
    assert [(m.gene, m.file_symbol, m.chromosome) for m in got.mutations] == [
        ("PRKN", "PARK2", "6")
    ]
    (note,) = got.notes
    assert "1 mutation under an older gene name, outside the panel gene it can refer to" in note
    assert got.unreadable_genes == frozenset()


@pytest.mark.parametrize("side", ["before", "after"])
def test_panel_gene_outside_its_span_is_noted(tmp_path: Path, side: str) -> None:
    tp53 = GENES["TP53"]
    edge, step = (tp53.start - 5000, -1) if side == "before" else (tp53.end + 5000, 1)
    near = _read(tmp_path, _row("TP53", Start_Position=edge))
    assert len(near.mutations) == 1
    assert near.notes == ()
    far = _read(tmp_path, _row("TP53", Start_Position=edge + step))
    assert (far.mutations, far.genes_seen) == ((), frozenset())
    assert (near.unreadable_genes, far.unreadable_genes) == (frozenset(), {"TP53"})
    (note,) = far.notes
    assert "1 mutation outside the gene" in note
    assert str(edge + step) not in note


def test_indel_counts_when_any_part_overlaps(tmp_path: Path) -> None:
    edge = GENES["TP53"].start - 5000
    row = {"Variant_Classification": "Frame_Shift_Del", "Reference_Allele": "CA"}
    reaches = _read(tmp_path, _row("TP53", Start_Position=edge - 3, End_Position=edge, **row))
    assert [m.end for m in reaches.mutations] == [edge]
    short = _read(tmp_path, _row("TP53", Start_Position=edge - 3, End_Position=edge - 1, **row))
    assert short.mutations == ()


@pytest.mark.parametrize("end", ["", "NA", "5"])
def test_unusable_end_comes_from_the_reference_length(tmp_path: Path, end: str) -> None:
    (m,) = _read(tmp_path, _row("TP53", Reference_Allele="CAG", End_Position=end)).mutations
    assert m.end == m.position + 2


def test_filtered_breaking_row(tmp_path: Path) -> None:
    got = _read(
        tmp_path,
        _row("TP53", FILTER="wga"),
        _row("RB1", FILTER="wga", Variant_Classification="Missense_Mutation"),
        _row("PTEN", FILTER="wga", Chromosome="1"),
        _row("NF1", FILTER="wga", t_alt_count=0),
    )
    assert got.filtered_hits == {"TP53"}
    assert (got.mutations, got.genes_seen, got.notes) == ((), frozenset(), ())


def test_silent_row_marks_gene_seen(tmp_path: Path) -> None:
    got = _read(tmp_path, _row("TP53", Variant_Classification="Silent"))
    assert (got.mutations, got.genes_seen) == ((), {"TP53"})


def test_row_without_supporting_reads_is_left_out_but_seen(tmp_path: Path) -> None:
    got = _read(tmp_path, _row("TP53", t_alt_count=0))
    assert (got.mutations, got.genes_seen) == ((), {"TP53"})
    (note,) = got.notes
    assert "1 mutation with no supporting reads" in note


def test_exact_duplicates_count_once(tmp_path: Path) -> None:
    outside = _row("TP53", Chromosome="1")
    got = _read(tmp_path, _row("TP53"), _row("TP53"), outside, outside)
    assert len(got.mutations) == 1
    assert "1 mutation outside" in got.notes[0]


def test_oncogenes_are_not_read(tmp_path: Path) -> None:
    got = _read(tmp_path, _row("MTOR"))
    assert (got.usable, got.mutations, got.genes_seen, got.notes) == (True, (), frozenset(), ())


@pytest.mark.parametrize("column", ["Hugo_Symbol", "Variant_Classification"])
def test_no_gene_or_effect_columns(tmp_path: Path, column: str) -> None:
    absent = read_annotated(_maf(tmp_path, _row("TP53"), without=(column,)), None, build=B37)
    assert (absent.usable, absent.reason) == (False, "no_annotation")
    empty = _read(tmp_path, _row("TP53", **{column: ""}))
    assert (empty.usable, empty.reason) == (False, "no_annotation")


def test_vcf(tmp_path: Path) -> None:
    path = tmp_path / "small.vcf"
    path.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    got = read_annotated(path, None, build=B37)
    assert (got.usable, got.reason) == (False, "vcf")


def test_other_samples_ignored(tmp_path: Path) -> None:
    path = _maf(
        tmp_path,
        _row("TP53"),
        _row("RB1", Tumor_Sample_Barcode="T2"),
        _row("PTEN", Tumor_Sample_Barcode="T2", FILTER="wga"),
    )
    got = read_annotated(path, "T1", build=B37)
    assert ([m.gene for m in got.mutations], got.genes_seen) == (["TP53"], {"TP53"})
    assert got.filtered_hits == frozenset()


def test_same_faults_are_refused_as_by_read_mutations(tmp_path: Path) -> None:
    path = _maf(tmp_path, _row("TP53"), _row("RB1", Tumor_Sample_Barcode="T2"))
    for sample, build in ((None, B37), ("T3", B37), ("T1", GenomeBuild.GRCH38)):
        with pytest.raises(InputError) as theirs:
            read_mutations(path, sample, build=build)
        with pytest.raises(InputError) as ours:
            read_annotated(path, sample, build=build)
        assert str(ours.value) == str(theirs.value)


def test_filtered_row_with_a_bad_position_does_not_stop_the_file(tmp_path: Path) -> None:
    path = _maf(tmp_path, _row("TP53"), _row("RB1", FILTER="wga", Start_Position="?"))
    read_mutations(path, build=B37)  # accepted, as it never looks at that row's position
    got = read_annotated(path, None, build=B37)
    assert ([m.gene for m in got.mutations], got.filtered_hits) == (["TP53"], frozenset())


def test_read_mutations_unchanged(tmp_path: Path) -> None:
    path = _maf(tmp_path, _row("TP53"), _row("KDM6A"), _row("RB1", FILTER="wga"))
    before = read_mutations(path, build=B37)
    read_annotated(path, None, build=B37)
    assert read_mutations(path, build=B37) == before


def test_file_with_the_columns_but_no_rows_has_no_passing_rows(tmp_path: Path) -> None:
    got = _read(tmp_path)
    assert (got.usable, got.reason, got.mutations) == (False, "no_passing_rows", ())


def test_all_rows_filtered(tmp_path: Path) -> None:
    rows = (_row("TP53", FILTER="wga"), _row("RB1", FILTER="wga"))
    got = _read(tmp_path, *rows)
    assert (got.usable, got.reason) == (False, "no_passing_rows")
    assert got.filtered_hits == {"TP53", "RB1"}
    assert (got.mutations, got.genes_seen, got.unreadable_genes) == ((), frozenset(), frozenset())
    bare = read_annotated(_maf(tmp_path, *rows, without=("Hugo_Symbol",)), None, build=B37)
    assert bare.reason == "no_annotation"


@pytest.mark.parametrize(
    "effect",
    [
        "stop_gained",
        "",
        "Unknown",
        "Start_Codon_SNP",
        "De_novo_Start_OutOfFrame",
        "Targeted_Region",
    ],
)
def test_unjudged_effect_makes_the_gene_unreadable(tmp_path: Path, effect: str) -> None:
    prkn = {"Chromosome": "6", "Start_Position": GENES["PRKN"].start + 100}
    got = _read(
        tmp_path,
        _row("TP53", Variant_Classification=effect),
        _row("PARK2", Variant_Classification=effect, **prkn),
        _row("RB1", Variant_Classification="Silent"),
    )
    assert (got.usable, got.mutations) == (True, ())
    assert got.unreadable_genes == {"TP53", "PRKN"}
    assert got.genes_seen == {"TP53", "PRKN", "RB1"}
    (note,) = got.notes
    assert "2 mutations with an effect Onca does not judge" in note


def test_positions_on_another_build_make_the_gene_unreadable(tmp_path: Path) -> None:
    (b38,) = [g for g in gene_panel(GenomeBuild.GRCH38) if g.gene == "TP53"]
    got = _read(tmp_path, _row("TP53", Start_Position=b38.start + 100, NCBI_Build=""))
    assert (got.usable, got.mutations, got.genes_seen) == (True, (), frozenset())
    assert got.unreadable_genes == {"TP53"}


@pytest.mark.parametrize("effect", ["stop_gained", "Unknown", "Stop_Codon_Del"])
def test_file_without_recognised_effects_is_unusable(tmp_path: Path, effect: str) -> None:
    other = _row("TP53", Variant_Classification=effect)
    got = _read(tmp_path, other)
    assert (got.usable, got.reason, got.genes_seen) == (False, "no_annotation", frozenset())
    mixed = _read(tmp_path, other, _row("RB1", Variant_Classification="Silent"))
    assert (mixed.usable, mixed.reason) == (True, None)


def test_only_the_chosen_samples_effects_make_a_file_usable(tmp_path: Path) -> None:
    path = _maf(
        tmp_path,
        _row("TP53", Variant_Classification="stop_gained"),
        _row("RB1", Tumor_Sample_Barcode="T2"),
    )
    assert read_annotated(path, "T1", build=B37).reason == "no_annotation"


def test_old_name_on_another_build_makes_the_gene_unreadable(tmp_path: Path) -> None:
    row = _row("FAM46C", Chromosome="1", Start_Position=118165500, NCBI_Build="")
    got = read_annotated(_maf(tmp_path, row), None, build=GenomeBuild.GRCH38)
    assert (got.mutations, got.genes_seen) == ((), frozenset())
    assert got.unreadable_genes == {"TENT5C"}
    assert "1 mutation under an older gene name" in got.notes[0]


@pytest.mark.parametrize("name", ["TP53", "FAM46C"])
def test_ignored_effect_outside_the_gene_is_only_noted(tmp_path: Path, name: str) -> None:
    chromosome = "17" if name == "TP53" else "1"
    for effect in ("Silent", "Intron"):
        got = _read(
            tmp_path,
            _row(name, Chromosome=chromosome, Start_Position=1000, Variant_Classification=effect),
        )
        assert got.unreadable_genes == frozenset()
        assert len(got.notes) == 1


@pytest.mark.parametrize(("ref", "alt"), [("0", "0"), ("", "0"), ("NA", "0")])
def test_unknown_depth_is_kept_without_counts(tmp_path: Path, ref: str, alt: str) -> None:
    counts = {"t_ref_count": ref, "t_alt_count": alt}
    got = _read(tmp_path, _row("TP53", **counts), _row("RB1", FILTER="wga", **counts))
    assert [(m.gene, m.ref_count, m.alt_count) for m in got.mutations] == [("TP53", None, None)]
    assert got.filtered_hits == {"RB1"}
    assert got.notes == ()


def test_unknown_depth_under_loh_is_likely_without_a_share(tmp_path: Path) -> None:
    (tp53,) = [g for g in gene_panel(GenomeBuild.GRCH38) if g.gene == "TP53"]
    row = _row(
        "TP53",
        Start_Position=tp53.start + 100,
        NCBI_Build="GRCh38",
        t_ref_count=0,
        t_alt_count=0,
    )
    annotated = read_annotated(_maf(tmp_path, row), None, build=GenomeBuild.GRCH38)
    profile = make_profile([("17", 1, 20_000_000, 2, 2, 0)], purity=0.8)
    block = compute_two_hit(profile, annotated, "exome", None)
    (out,) = [g for g in block.genes if g.gene == "TP53"]
    assert out.answer == "likely"
    assert out.events[0].mutated_share is None


@pytest.mark.parametrize(
    "name",
    ["", ".", "NA", "Unknown", "UNKNOWN", "-", "None", "nan", "n/a", "ENSG00000141510"],
)
def test_row_without_a_gene_symbol_inside_a_suppressor(tmp_path: Path, name: str) -> None:
    tp53 = GENES["TP53"]
    here = {"Chromosome": "17", "Start_Position": tp53.start}
    named = _row("RB1", Variant_Classification="Silent")
    for effect in ("Nonsense_Mutation", "Missense_Mutation", "stop_gained"):
        got = _read(tmp_path, named, _row(name, Variant_Classification=effect, **here))
        assert (got.mutations, got.unreadable_genes) == ((), {"TP53"})
        (note,) = got.notes
        assert "1 mutation without a gene symbol, inside a panel tumour suppressor" in note
    for changed in (
        {"Variant_Classification": "Intron"},
        {"Start_Position": tp53.start - 1},  # no flank here
        {"FILTER": "wga", "t_alt_count": 0},
        {"FILTER": "wga", "Variant_Classification": "Missense_Mutation"},
    ):
        got = _read(tmp_path, named, _row(name, **(here | changed)))
        assert (got.unreadable_genes, got.notes) == (frozenset(), ())
        assert got.filtered_hits == frozenset()
    for counts in ({}, {"t_ref_count": 0, "t_alt_count": 0}):
        got = _read(tmp_path, named, _row(name, FILTER="wga", **here, **counts))
        assert (got.unreadable_genes, got.notes) == (frozenset(), ())
        assert got.filtered_hits == {"TP53"}


def test_panel_symbol_is_matched_in_any_case(tmp_path: Path) -> None:
    here = {"Chromosome": "17", "Start_Position": GENES["TP53"].start + 100}
    (m,) = _read(tmp_path, _row("tp53", **here)).mutations
    assert (m.gene, m.file_symbol) == ("TP53", "tp53")
    far = _read(tmp_path, _row("tp53", **(here | {"Chromosome": "1"})))
    assert far.unreadable_genes == {"TP53"}  # its own name, not an old one
    assert "outside the gene the file names" in far.notes[0]
    prkn = {"Chromosome": "6", "Start_Position": GENES["PRKN"].start + 100}
    assert _read(tmp_path, _row("park2", **prkn)).mutations == ()  # old names keep their case


def test_another_gene_name_inside_a_suppressor_is_ignored(tmp_path: Path) -> None:
    row = _row("NEIGHBOUR", Chromosome="17", Start_Position=GENES["TP53"].start + 100)
    got = _read(tmp_path, row)
    assert (got.mutations, got.unreadable_genes, got.notes) == ((), frozenset(), ())
