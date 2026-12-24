"""Tests for the MAF/VCF mutation reader."""

from __future__ import annotations

import gzip
import hashlib
from pathlib import Path

import pytest

from onca.errors import InputError
from onca.genome import GenomeBuild
from onca.ingest.mutations import SNV, read_mutations

DATA = Path(__file__).parent / "data"
B37 = GenomeBuild.GRCH37


def _fixture(tmp_path: Path, name: str) -> Path:
    """Copy a stored fixture (kept as .txt so no genomic file is tracked) to its real name."""
    out = tmp_path / name
    out.write_bytes((DATA / f"{name}.txt").read_bytes())
    return out


def _note_with(notes: tuple[str, ...], word: str) -> str:
    matches = [n for n in notes if word in n]
    assert matches, f"no note mentioning {word!r} in {notes}"
    return matches[0]


def test_maf_reads_counts(tmp_path: Path) -> None:
    path = _fixture(tmp_path, "mutations_small.maf")
    ms = read_mutations(path, build=B37)
    assert ms.source_format == "maf"
    assert ms.input_sha256 == hashlib.sha256(path.read_bytes()).hexdigest()
    assert ms.snvs == (
        SNV(chromosome="1", position=100, ref="A", alt="T", ref_count=80, alt_count=20),
        SNV(chromosome="2", position=200, ref="C", alt="G", ref_count=50, alt_count=10),
        SNV(chromosome="7", position=700, ref="T", alt="C", ref_count=60, alt_count=30),
    )
    assert "1 " in _note_with(ms.notes, "indel")
    assert "1 " in _note_with(ms.notes, "chromosomes 1-22")
    assert "1 " in _note_with(ms.notes, "no supporting reads")
    assert "GRCh37" in _note_with(ms.notes, "build")
    assert len(ms.notes) == 4


def test_vcf_ad_reads_named_sample(tmp_path: Path) -> None:
    ms = read_mutations(_fixture(tmp_path, "mutations_mutect2.vcf"), sample="TUMOR", build=B37)
    assert ms.source_format == "vcf"
    assert ms.sample == "TUMOR"
    assert ms.snvs == (
        SNV(chromosome="1", position=100, ref="A", alt="T", ref_count=80, alt_count=20),
        SNV(chromosome="2", position=200, ref="C", alt="G", ref_count=50, alt_count=10),
        SNV(chromosome="4", position=400, ref="A", alt="C", ref_count=60, alt_count=10),
        SNV(chromosome="4", position=400, ref="A", alt="T", ref_count=60, alt_count=5),
    )
    assert "1 " in _note_with(ms.notes, "FILTER")


def test_two_sample_vcf_needs_sample_choice(tmp_path: Path) -> None:
    with pytest.raises(InputError) as exc:
        read_mutations(_fixture(tmp_path, "mutations_mutect2.vcf"), build=B37)
    text = str(exc.value) + " ".join(exc.value.problems)
    assert "NORMAL" in text
    assert "TUMOR" in text


def test_unknown_sample_named(tmp_path: Path) -> None:
    with pytest.raises(InputError) as exc:
        read_mutations(_fixture(tmp_path, "mutations_mutect2.vcf"), sample="BOGUS", build=B37)
    assert "BOGUS" in str(exc.value)


def test_vcf_without_ad_explains(tmp_path: Path) -> None:
    with pytest.raises(InputError) as exc:
        read_mutations(_fixture(tmp_path, "mutations_strelka.vcf"), sample="TUMOR", build=B37)
    text = str(exc.value) + " ".join(exc.value.problems)
    assert "AD" in text
    assert "t_ref_count" in text
    assert "t_alt_count" in text


def test_duplicates_dropped(tmp_path: Path) -> None:
    header = (
        "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\t"
        "t_ref_count\tt_alt_count\n"
    )
    p = tmp_path / "dup.maf"
    p.write_text(header + "1\t100\tA\tT\t80\t20\n1\t100\tA\tT\t80\t20\n2\t5\tC\tG\t9\t1\n")
    ms = read_mutations(p, build=B37)
    assert len(ms.snvs) == 2
    assert "1 " in _note_with(ms.notes, "duplicate")


def test_chr_prefix_stripped(tmp_path: Path) -> None:
    header = (
        "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\t"
        "t_ref_count\tt_alt_count\n"
    )
    p = tmp_path / "chr.maf"
    p.write_text(header + "chr3\t100\tA\tT\t80\t20\n3\t100\tA\tT\t80\t20\n")
    ms = read_mutations(p, build=B37)
    assert [s.chromosome for s in ms.snvs] == ["3"]


@pytest.mark.parametrize(
    ("name", "sample"), [("mutations_small.maf", None), ("mutations_mutect2.vcf", "TUMOR")]
)
def test_gzip_inputs(tmp_path: Path, name: str, sample: str | None) -> None:
    plain = _fixture(tmp_path, name)
    gz = tmp_path / (name + ".gz")
    gz.write_bytes(gzip.compress(plain.read_bytes()))
    a = read_mutations(plain, sample=sample, build=B37)
    b = read_mutations(gz, sample=sample, build=B37)
    assert a.snvs == b.snvs
    assert a.notes == b.notes
    assert a.source_format == b.source_format


@pytest.mark.parametrize(
    "row",
    ["chr1\t100\t.\tA\tT\t.\tPASS", "chr1\tabc\t.\tA\tT\t.\tPASS\t.\tGT:AD\t0/1:5,5"],
)
def test_malformed_vcf_row_is_plain_error(tmp_path: Path, row: str) -> None:
    header = (
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="d">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n"
    )
    p = tmp_path / "bad.vcf"
    p.write_text(header + row + "\n")
    with pytest.raises(InputError):
        read_mutations(p, build=B37)


# --- genome build agreement with the segments --------------------------------------------

_MAF_BUILD_HEADER = (
    "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\t"
    "t_ref_count\tt_alt_count\tNCBI_Build\n"
)


def _maf_with_build(tmp_path: Path, *builds: str) -> Path:
    p = tmp_path / "b.maf"
    rows = "".join(f"1\t{100 + i}\tA\tT\t80\t20\t{b}\n" for i, b in enumerate(builds))
    p.write_text(_MAF_BUILD_HEADER + rows)
    return p


def _vcf_with_header(tmp_path: Path, extra_header: str) -> Path:
    p = tmp_path / "b.vcf"
    p.write_text(
        "##fileformat=VCFv4.2\n"
        + extra_header
        + '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="d">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n"
        "chr1\t100\t.\tA\tT\t.\tPASS\t.\tGT:AD\t0/1:80,20\n"
    )
    return p


@pytest.mark.parametrize("stated", ["GRCh38", "38", "hg38"])
def test_maf_build_mismatch_refused(tmp_path: Path, stated: str) -> None:
    with pytest.raises(InputError) as exc:
        read_mutations(_maf_with_build(tmp_path, stated), build=GenomeBuild.GRCH37)
    text = str(exc.value) + " ".join(exc.value.problems)
    assert "GRCh38" in text
    assert "GRCh37" in text


@pytest.mark.parametrize("stated", ["GRCh37", "37", "hg19"])
def test_maf_build_match_accepted_without_note(tmp_path: Path, stated: str) -> None:
    ms = read_mutations(_maf_with_build(tmp_path, stated), build=GenomeBuild.GRCH37)
    assert len(ms.snvs) == 1
    assert not any("build" in n for n in ms.notes)


def test_maf_mixed_builds_refused(tmp_path: Path) -> None:
    with pytest.raises(InputError):
        read_mutations(_maf_with_build(tmp_path, "GRCh37", "GRCh38"), build=GenomeBuild.GRCH37)


def test_maf_without_build_column_notes_assumption(tmp_path: Path) -> None:
    ms = read_mutations(_fixture(tmp_path, "mutations_small.maf"), build=GenomeBuild.GRCH38)
    note = _note_with(ms.notes, "build")
    assert "GRCh38" in note


def test_vcf_contig_lengths_mismatch_refused(tmp_path: Path) -> None:
    # chr1 length 248,956,422 is GRCh38.
    p = _vcf_with_header(tmp_path, "##contig=<ID=chr1,length=248956422>\n")
    with pytest.raises(InputError):
        read_mutations(p, build=GenomeBuild.GRCH37)


def test_vcf_contig_lengths_match_accepted(tmp_path: Path) -> None:
    p = _vcf_with_header(tmp_path, "##contig=<ID=1,length=249250621>\n")
    ms = read_mutations(p, build=GenomeBuild.GRCH37)
    assert len(ms.snvs) == 1
    assert not any("build" in n for n in ms.notes)


@pytest.mark.parametrize(
    "line",
    [
        "##reference=file:///refs/GRCh38_full_analysis_set.fa\n",
        "##reference=file:///refs/Homo_sapiens_assembly38.fasta\n",
        "##reference=hg38\n",
    ],
)
def test_vcf_reference_line_mismatch_refused(tmp_path: Path, line: str) -> None:
    with pytest.raises(InputError):
        read_mutations(_vcf_with_header(tmp_path, line), build=GenomeBuild.GRCH37)


def test_vcf_reference_line_hs37d5_matches_grch37(tmp_path: Path) -> None:
    p = _vcf_with_header(tmp_path, "##reference=file:///refs/hs37d5.fa.gz\n")
    ms = read_mutations(p, build=GenomeBuild.GRCH37)
    assert not any("build" in n for n in ms.notes)


def test_vcf_without_build_notes_assumption(tmp_path: Path) -> None:
    ms = read_mutations(_vcf_with_header(tmp_path, ""), build=GenomeBuild.GRCH37)
    assert "GRCh37" in _note_with(ms.notes, "build")


# --- MAF comment lines -------------------------------------------------------------------

_MAF_HEADER = (
    "Hugo_Symbol\tChromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\t"
    "t_ref_count\tt_alt_count\n"
)


@pytest.mark.parametrize(
    "comments",
    [
        "#version 2.4\n",
        "#version gdc-1.0.0\n#filedate 20260101\n#n.analyzed.samples 1\n",
        "#version 2.4\n\n",
    ],
)
@pytest.mark.parametrize("name", ["t.maf", "mutations.txt"])
def test_maf_leading_comment_lines_skipped(tmp_path: Path, comments: str, name: str) -> None:
    # ING-01: vcf2maf writes "#version 2.4" before the header.
    p = tmp_path / name
    p.write_text(comments + _MAF_HEADER + "TP53\tchr17\t7675088\tC\tT\t40\t60\n")
    ms = read_mutations(p, build=GenomeBuild.GRCH38)
    assert ms.source_format == "maf"
    assert ms.snvs == (
        SNV(chromosome="17", position=7675088, ref="C", alt="T", ref_count=40, alt_count=60),
    )


# --- MAF FILTER, quotes, short rows, damaged files ---------------------------------------


def _maf(tmp_path: Path, header: str, *rows: str) -> Path:
    p = tmp_path / "m.maf"
    p.write_text(header + "".join(r + "\n" for r in rows))
    return p


def test_maf_filter_applied_and_counted_like_vcf(tmp_path: Path) -> None:
    # ING-03: only the failing calls go; PASS and "no filter information" stay.
    header = _MAF_HEADER.rstrip("\n") + "\tFILTER\n"
    filters = ["PASS", ".", "", "panel_of_normals", "common_variant", "PASS;common_variant"]
    rows = [f"G\t1\t{100 + i}\tA\tT\t80\t20\t{f}" for i, f in enumerate(filters)]
    ms = read_mutations(_maf(tmp_path, header, *rows), build=B37)
    assert [s.position for s in ms.snvs] == [100, 101, 102]
    assert "Dropped 3 mutations: FILTER was not PASS." in ms.notes


def test_maf_without_filter_column_drops_nothing(tmp_path: Path) -> None:
    ms = read_mutations(_maf(tmp_path, _MAF_HEADER, "G\t1\t100\tA\tT\t80\t20"), build=B37)
    assert len(ms.snvs) == 1 and not any("FILTER" in n for n in ms.notes)


def test_maf_stray_quote_does_not_swallow_rows(tmp_path: Path) -> None:
    # ING-12: an unclosed quote took in every later row, with no note.
    header = _MAF_HEADER.rstrip("\n") + "\tnote\n"
    rows = [f"G\t1\t{100 + i}\tA\tT\t80\t20\t{n}" for i, n in enumerate(['"abc', "x", "x", "x"])]
    ms = read_mutations(_maf(tmp_path, header, *rows), build=B37)
    assert [s.position for s in ms.snvs] == [100, 101, 102, 103]


def test_maf_with_every_field_quoted_still_reads(tmp_path: Path) -> None:
    # R's write.table quotes text by default.
    header = "\t".join(f'"{c}"' for c in _MAF_HEADER.strip().split("\t")) + "\n"
    ms = read_mutations(_maf(tmp_path, header, '"G"\t"1"\t100\t"A"\t"T"\t80\t20'), build=B37)
    assert ms.snvs == (
        SNV(chromosome="1", position=100, ref="A", alt="T", ref_count=80, alt_count=20),
    )


def test_maf_short_or_long_row_is_plain_error(tmp_path: Path) -> None:
    good = "G\t1\t100\tA\tT\t80\t20"
    for bad in ("G\t1\t200\tA\tT", good + "\t30"):
        with pytest.raises(InputError) as exc:
            read_mutations(_maf(tmp_path, "#version 2.4\n" + _MAF_HEADER, good, bad), build=B37)
        assert "row 4" in " ".join(exc.value.problems)  # comment 1, header 2, good row 3


def test_vcf_short_row_is_counted(tmp_path: Path) -> None:
    # ING-13: the first record stops before the tumour's column.
    p = tmp_path / "v.vcf"
    p.write_text(
        '##fileformat=VCFv4.2\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description="d">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tN\tT\n"
        "1\t10\t.\tA\tT\t.\tPASS\t.\tAD\t9,0\n"
        "1\t11\t.\tA\tT\t.\tPASS\t.\tAD\t9,0\t9,5\n"
    )
    ms = read_mutations(p, sample="T", build=B37)
    assert [s.position for s in ms.snvs] == [11]
    assert "Dropped 1 mutation: no usable read counts." in ms.notes


def test_unreadable_mutation_files_are_plain_errors(tmp_path: Path) -> None:
    text = _MAF_HEADER + "G\t1\t100\tA\tT\t80\t20\n"
    latin = tmp_path / "l.maf"
    latin.write_bytes((text + "G\u00e9\t1\t101\tA\tT\t80\t20\n").encode("latin-1"))
    cut = tmp_path / "c.maf.gz"
    cut.write_bytes(gzip.compress(text.encode() * 200)[:-20])
    for path in (latin, cut):
        with pytest.raises(InputError, match="could not be read"):
            read_mutations(path, build=B37)


def test_infinite_read_count_is_no_count(tmp_path: Path) -> None:
    ms = read_mutations(_maf(tmp_path, _MAF_HEADER, "G\t1\t100\tA\tT\tinf\t20"), build=B37)
    assert ms.snvs == () and "Dropped 1 mutation: no usable read counts." in ms.notes


def test_mutation_file_too_large_once_unpacked_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    text = "#version 2.4\n" + "#" * 5000
    path = tmp_path / "x.tsv.gz"
    path.write_bytes(gzip.compress(text.encode()))
    monkeypatch.setattr("onca.ingest.unpack.MAX_UNPACKED_BYTES", 4000)
    with pytest.raises(InputError, match="larger than 1 GB once unpacked"):
        read_mutations(path, build=B37)
