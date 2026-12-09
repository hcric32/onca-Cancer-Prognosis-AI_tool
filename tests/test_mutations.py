"""Tests for the MAF/VCF mutation reader."""

from __future__ import annotations

import gzip
import hashlib
from pathlib import Path

import pytest

from onca.errors import InputError
from onca.ingest.mutations import SNV, read_mutations

DATA = Path(__file__).parent / "data"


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
    ms = read_mutations(path)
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
    assert len(ms.notes) == 3


def test_vcf_ad_reads_named_sample(tmp_path: Path) -> None:
    ms = read_mutations(_fixture(tmp_path, "mutations_mutect2.vcf"), sample="TUMOR")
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
        read_mutations(_fixture(tmp_path, "mutations_mutect2.vcf"))
    text = str(exc.value) + " ".join(exc.value.problems)
    assert "NORMAL" in text
    assert "TUMOR" in text


def test_unknown_sample_named(tmp_path: Path) -> None:
    with pytest.raises(InputError) as exc:
        read_mutations(_fixture(tmp_path, "mutations_mutect2.vcf"), sample="BOGUS")
    assert "BOGUS" in str(exc.value)


def test_vcf_without_ad_explains(tmp_path: Path) -> None:
    with pytest.raises(InputError) as exc:
        read_mutations(_fixture(tmp_path, "mutations_strelka.vcf"), sample="TUMOR")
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
    ms = read_mutations(p)
    assert len(ms.snvs) == 2
    assert "1 " in _note_with(ms.notes, "duplicate")


def test_chr_prefix_stripped(tmp_path: Path) -> None:
    header = (
        "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\t"
        "t_ref_count\tt_alt_count\n"
    )
    p = tmp_path / "chr.maf"
    p.write_text(header + "chr3\t100\tA\tT\t80\t20\n3\t100\tA\tT\t80\t20\n")
    ms = read_mutations(p)
    assert [s.chromosome for s in ms.snvs] == ["3"]


@pytest.mark.parametrize(
    ("name", "sample"), [("mutations_small.maf", None), ("mutations_mutect2.vcf", "TUMOR")]
)
def test_gzip_inputs(tmp_path: Path, name: str, sample: str | None) -> None:
    plain = _fixture(tmp_path, name)
    gz = tmp_path / (name + ".gz")
    gz.write_bytes(gzip.compress(plain.read_bytes()))
    a = read_mutations(plain, sample=sample)
    b = read_mutations(gz, sample=sample)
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
        read_mutations(p)
