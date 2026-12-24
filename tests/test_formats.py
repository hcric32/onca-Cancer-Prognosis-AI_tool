import gzip
from pathlib import Path

import pytest

from onca.errors import InputError
from onca.genome import GenomeBuild
from onca.ingest.formats import SegmentFormat, detect_format, load_profile


def write(tmp_path: Path, name: str, text: str) -> Path:
    p = tmp_path / name
    p.write_text(text)
    return p


ASCAT = (
    "sample\tchr\tstartpos\tendpos\tnMajor\tnMinor\nT1\t1\t1\t1000\t2\t1\nT1\tchr2\t1\t5000\t1\t1\n"
)


def test_detects_each_format() -> None:
    assert (
        detect_format(["sample", "chr", "startpos", "endpos", "nMajor", "nMinor"])
        is SegmentFormat.ASCAT
    )
    assert detect_format(["chrom", "start", "end", "tcn.em", "lcn.em"]) is SegmentFormat.FACETS
    assert (
        detect_format(
            [
                "chromosome",
                "start",
                "end",
                "copyNumber",
                "majorAlleleCopyNumber",
                "minorAlleleCopyNumber",
            ]
        )
        is SegmentFormat.PURPLE
    )
    assert (
        detect_format(["chromosome", "start", "end", "gene", "log2", "cn"]) is SegmentFormat.CNVKIT
    )
    assert detect_format(["chromosome", "start", "end", "total_cn"]) is SegmentFormat.GENERIC


def test_parses_ascat(tmp_path: Path) -> None:
    prof = load_profile(write(tmp_path, "a.txt", ASCAT), GenomeBuild.GRCH38)
    assert prof.source_format == "ascat"
    assert prof.sample_label == "T1"
    assert [(s.chromosome, s.total_cn, s.major_cn, s.minor_cn) for s in prof.segments] == [
        ("1", 3.0, 2.0, 1.0),
        ("2", 2.0, 1.0, 1.0),
    ]
    assert len(prof.input_sha256) == 64


def test_parses_facets_with_missing_minor(tmp_path: Path) -> None:
    text = "ID\tchrom\tstart\tend\ttcn.em\tlcn.em\nT1\t1\t1\t1000\t3\t1\nT1\t23\t1\t500\t1\tNA\n"
    prof = load_profile(write(tmp_path, "f.tsv", text), GenomeBuild.GRCH38)
    first, second = prof.segments
    assert (first.total_cn, first.major_cn, first.minor_cn) == (3.0, 2.0, 1.0)
    assert (second.chromosome, second.major_cn, second.minor_cn) == ("X", None, None)
    # A missing minor allele on chrX only does not matter: autosomes are fully allele-specific.
    assert prof.has_allele_specific


def test_parses_purple_and_clamps_tiny_negatives(tmp_path: Path) -> None:
    text = (
        "chromosome\tstart\tend\tcopyNumber\tmajorAlleleCopyNumber\tminorAlleleCopyNumber\n"
        "chr1\t1\t1000\t2.02\t2.03\t-0.01\n"
    )
    seg = load_profile(write(tmp_path, "p.tsv", text), GenomeBuild.GRCH38).segments[0]
    assert seg.minor_cn == 0.0


def test_parses_cnvkit_call_output_zero_based(tmp_path: Path) -> None:
    text = "chromosome\tstart\tend\tgene\tlog2\tcn\tcn1\tcn2\nchr1\t0\t1000\t-\t0.58\t3\t2\t1\n"
    seg = load_profile(write(tmp_path, "c.call.cns", text), GenomeBuild.GRCH38).segments[0]
    assert (seg.start, seg.end, seg.total_cn, seg.major_cn, seg.minor_cn) == (
        1,
        1000,
        3.0,
        2.0,
        1.0,
    )


def test_parses_comma_separated_generic(tmp_path: Path) -> None:
    text = "chromosome,start,end,total_cn\n1,1,1000,2\n"
    prof = load_profile(write(tmp_path, "g.csv", text), GenomeBuild.GRCH38)
    assert prof.segments[0].total_cn == 2.0


# Review Focus 1: log2 ratio input (e.g. CNVkit .cns before `cnvkit.py call`)
def test_rejects_log2_ratio_file_with_remedy(tmp_path: Path) -> None:
    text = "chromosome\tstart\tend\tgene\tlog2\tdepth\tweight\nchr1\t0\t1000\t-\t0.3\t50\t1\n"
    with pytest.raises(InputError) as exc:
        load_profile(write(tmp_path, "x.cns", text), GenomeBuild.GRCH38)
    msg = str(exc.value) + " ".join(exc.value.problems)
    assert "log2" in msg
    assert "absolute copy number" in msg
    assert "cnvkit.py call" in msg


# Review Focus 2: multi-sample file with no sample chosen
def test_multi_sample_file_requires_choice(tmp_path: Path) -> None:
    text = ASCAT + "T2\t1\t1\t1000\t1\t1\n"
    path = write(tmp_path, "multi.txt", text)
    with pytest.raises(InputError) as exc:
        load_profile(path, GenomeBuild.GRCH38)
    assert "T1" in " ".join(exc.value.problems) and "T2" in " ".join(exc.value.problems)
    assert load_profile(path, GenomeBuild.GRCH38, sample="T2").sample_label == "T2"


def test_unknown_sample_is_reported(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="not found"):
        load_profile(write(tmp_path, "a.txt", ASCAT), GenomeBuild.GRCH38, sample="NOPE")


def test_unrecognised_columns_list_supported_formats(tmp_path: Path) -> None:
    with pytest.raises(InputError) as exc:
        load_profile(write(tmp_path, "u.tsv", "a\tb\n1\t2\n"), GenomeBuild.GRCH38)
    assert "ASCAT" in " ".join(exc.value.problems)


def test_bad_rows_are_reported_with_row_numbers(tmp_path: Path) -> None:
    text = "chromosome\tstart\tend\ttotal_cn\n1\t1\t1000\t2\nchr25\t1\t100\t2\n"
    with pytest.raises(InputError) as exc:
        load_profile(write(tmp_path, "bad.tsv", text), GenomeBuild.GRCH38)
    assert any("row 3" in p for p in exc.value.problems)


# Review fix round 1: pydantic ValidationError text must not leak to users
def test_pydantic_validation_errors_are_plain_english(tmp_path: Path) -> None:
    text = "chromosome\tstart\tend\ttotal_cn\n1\t1000\t1\t2\n"
    with pytest.raises(InputError) as exc:
        load_profile(write(tmp_path, "endbeforestart.tsv", text), GenomeBuild.GRCH38)
    problem = next(p for p in exc.value.problems if "row 2" in p)
    assert "end" in problem and "start" in problem
    assert "pydantic" not in problem.lower()
    assert "errors.pydantic.dev" not in problem
    assert "\n" not in problem


def test_row_numbers_refer_to_the_file_after_sample_filtering(tmp_path: Path) -> None:
    text = ASCAT + "T2\t1\t1\t1000\t1\t1\nT2\tchr25\t1\t1000\t1\t1\n"
    with pytest.raises(InputError) as exc:
        load_profile(write(tmp_path, "multi.txt", text), GenomeBuild.GRCH38, sample="T2")
    # Header is row 1; T1 occupies rows 2-3; T2's bad row is row 5 of the file.
    assert any(p.startswith("row 5:") for p in exc.value.problems), exc.value.problems


NON_STANDARD = [
    "chrM",
    "MT",
    "GL000192.1",
    "KI270728.1",
    "chr1_KI270706v1_random",
    "chr7_KI270803v1_alt",
    "chrUn_gl000220",
    "hs37d5",
    "chrEBV",
]


def test_non_standard_contigs_are_dropped_with_one_notice(tmp_path: Path) -> None:
    rows = ["chromosome\tstart\tend\ttotal_cn", "1\t1\t1000\t2"]
    rows += [f"{name}\t1\t100\t2" for name in NON_STANDARD]
    prof = load_profile(write(tmp_path, "contigs.tsv", "\n".join(rows) + "\n"), GenomeBuild.GRCH38)
    assert [s.chromosome for s in prof.segments] == ["1"]
    assert len(prof.ingest_notes) == 1
    note = prof.ingest_notes[0]
    assert f"{len(NON_STANDARD)} segments" in note
    for name in NON_STANDARD:
        assert name in note


def test_other_unknown_chromosome_names_still_error(tmp_path: Path) -> None:
    text = "chromosome\tstart\tend\ttotal_cn\n1\t1\t1000\t2\nchrQ\t1\t100\t2\n"
    with pytest.raises(InputError) as exc:
        load_profile(write(tmp_path, "q.tsv", text), GenomeBuild.GRCH38)
    assert any("row 3" in p and "chrQ" in p for p in exc.value.problems)


def test_no_notes_for_standard_file(tmp_path: Path) -> None:
    assert load_profile(write(tmp_path, "a.txt", ASCAT), GenomeBuild.GRCH38).ingest_notes == ()


GDC = (
    "GDC_Aliquot\tChromosome\tStart\tEnd\tCopy_Number\tMajor_Copy_Number\tMinor_Copy_Number\n"
    "a1\tchr1\t62920\t121705338\t2\t1\t1\n"
    "a1\tchr1\t143541857\t208745550\t4\t3\t1\n"
)


def test_detects_gdc_ascat() -> None:
    cols = GDC.splitlines()[0].split("\t")
    assert detect_format(cols) is SegmentFormat.GDC_ASCAT


def test_parses_gdc_ascat(tmp_path: Path) -> None:
    p = load_profile(write(tmp_path, "x.seg.txt", GDC), GenomeBuild.GRCH38)
    assert p.source_format == "gdc_ascat"
    assert p.sample_label == "a1"
    s = p.segments[1]
    assert (s.chromosome, s.start, s.end) == ("1", 143541857, 208745550)
    assert (s.total_cn, s.major_cn, s.minor_cn) == (4.0, 3.0, 1.0)


def test_gdc_ascat_total_must_equal_major_plus_minor(tmp_path: Path) -> None:
    bad = GDC.replace("4\t3\t1", "5\t3\t1")
    with pytest.raises(InputError) as e:
        load_profile(write(tmp_path, "x.seg.txt", bad), GenomeBuild.GRCH38)
    assert "row 3" in " ".join(e.value.problems)


# ING-04 / EVO-4: the major allele is by definition the one with more copies.
@pytest.mark.parametrize(
    "text",
    [
        "chromosome\tstart\tend\ttotal_cn\tmajor_cn\tminor_cn\n"
        "1\t1\t1000\t3\t1\t2\n1\t1001\t2000\t2\t0\t2\n1\t2001\t3000\t4\t3\t1\n",
        "sample\tchr\tstartpos\tendpos\tnMajor\tnMinor\n"
        "T\t1\t1\t1000\t1\t2\nT\t1\t1001\t2000\t0\t2\nT\t1\t2001\t3000\t3\t1\n",
    ],
)
def test_minor_above_major_is_ordered_with_a_note(tmp_path: Path, text: str) -> None:
    prof = load_profile(write(tmp_path, "s.tsv", text), GenomeBuild.GRCH38)
    assert [(s.total_cn, s.major_cn, s.minor_cn) for s in prof.segments] == [
        (3.0, 2.0, 1.0),
        (2.0, 2.0, 0.0),
        (4.0, 3.0, 1.0),
    ]
    assert prof.ingest_notes == (
        "2 segments listed a minor copy number above the major one; Onca took the larger as "
        "the major. Check that the file's columns are what their names say.",
    )


# ING-08: FACETS cf.em (the share of cells with the segment's copy number) is not used.
def test_facets_cell_fraction_is_noted(tmp_path: Path) -> None:
    head = "ID\tchrom\tstart\tend\tcf.em\ttcn.em\tlcn.em\n"
    partial = head + "T1\t1\t1\t1000\t1\t2\t1\nT1\t2\t1\t1000\t0.2\t3\t1\nT1\t3\t1\t9\tNA\t2\t1\n"
    prof = load_profile(write(tmp_path, "f.tsv", partial), GenomeBuild.GRCH38)
    assert prof.ingest_notes == (
        "This FACETS file gives the fraction of cells for each segment (cf.em). Onca does not "
        "use it: every segment is read as if all tumour cells had it, so a change in only some "
        "tumour cells counts in full.",
    )
    assert [s.total_cn for s in prof.segments] == [2.0, 3.0, 2.0]
    whole = head + "T1\t1\t1\t1000\t1\t2\t1\n"
    assert load_profile(write(tmp_path, "g.tsv", whole), GenomeBuild.GRCH38).ingest_notes == ()


# ING-06: R's write.table writes a row-name column that the header does not name.
@pytest.mark.parametrize("names", [("1", "2", "4"), ("T.1", "T.2", "T.4")])
def test_r_row_names_are_ignored(tmp_path: Path, names: tuple[str, str, str]) -> None:
    text = (
        '"sample"\t"chr"\t"startpos"\t"endpos"\t"nMajor"\t"nMinor"\n'
        f'"{names[0]}"\t"T1"\t"1"\t1\t1000\t2\t1\n'
        f'"{names[1]}"\t"T1"\t"2"\t1\t5000\t1\t1\n'
    )
    prof = load_profile(write(tmp_path, "r.txt", text), GenomeBuild.GRCH38)
    assert prof.sample_label == "T1"
    assert [(s.chromosome, s.start, s.end, s.major_cn, s.minor_cn) for s in prof.segments] == [
        ("1", 1, 1000, 2.0, 1.0),
        ("2", 1, 5000, 1.0, 1.0),
    ]
    bad = text + f'"{names[2]}"\t"T1"\t"chr25"\t1\t100\t1\t1\n'
    with pytest.raises(InputError) as exc:
        load_profile(write(tmp_path, "bad.txt", bad), GenomeBuild.GRCH38)
    assert exc.value.problems[0].startswith("row 4:")


def test_rows_with_several_unnamed_columns_are_refused(tmp_path: Path) -> None:
    text = "chromosome\tstart\tend\ttotal_cn\nx\ty\t1\t1\t1000\t2\n"
    with pytest.raises(InputError, match="more columns than its header"):
        load_profile(write(tmp_path, "m.tsv", text), GenomeBuild.GRCH38)


def test_rows_ending_in_an_extra_separator_are_refused_plainly(tmp_path: Path) -> None:
    # pandas reads these like row names, which shifts every column by one.
    text = ASCAT.replace("\n", "\t\n").replace("nMinor\t\n", "nMinor\n")
    with pytest.raises(InputError, match="extra separator"):
        load_profile(write(tmp_path, "t.txt", text), GenomeBuild.GRCH38)


# ING-10: malformed files give an input message, never a traceback.
def test_header_only_file_with_a_sample_column(tmp_path: Path) -> None:
    with pytest.raises(InputError, match="no copy-number segments"):
        load_profile(write(tmp_path, "h.txt", ASCAT.splitlines()[0] + "\n"), GenomeBuild.GRCH38)


@pytest.mark.parametrize("row", ["1\t1\tinf\t2", "1\tinf\t100\t2", "1\t1\t100\tinf"])
def test_infinite_values_are_row_problems(tmp_path: Path, row: str) -> None:
    text = f"chromosome\tstart\tend\ttotal_cn\n{row}\n"
    with pytest.raises(InputError) as exc:
        load_profile(write(tmp_path, "i.tsv", text), GenomeBuild.GRCH38)
    assert exc.value.problems == ["row 2: 'inf' is not a finite number"]


def test_unreadable_segment_files_are_plain_errors(tmp_path: Path) -> None:
    good = "chromosome\tstart\tend\ttotal_cn\n1\t1\t100\t2\n"
    binary = tmp_path / "x.tsv"
    binary.write_bytes(b"PK\x03\x04\xff\xfe\x00\x81" * 40)
    cut = tmp_path / "x.tsv.gz"
    cut.write_bytes(gzip.compress(good.encode() * 500)[:-20])
    not_gz = tmp_path / "y.tsv.gz"
    not_gz.write_text(good)
    empty = write(tmp_path, "empty.tsv", "")
    for path in (binary, cut, not_gz, empty):
        with pytest.raises(InputError, match="could not be read"):
            load_profile(path, GenomeBuild.GRCH38)


# ING-11: only values that cannot be a ploidy are refused.
@pytest.mark.parametrize("ploidy", [0.0, -1.0, float("inf"), float("nan")])
def test_impossible_ploidy_is_a_plain_error(tmp_path: Path, ploidy: float) -> None:
    with pytest.raises(InputError) as exc:
        load_profile(write(tmp_path, "a.txt", ASCAT), GenomeBuild.GRCH38, ploidy=ploidy)
    assert str(exc.value) == f"ploidy must be a number above 0 (got {ploidy:g})."


def test_unusual_but_possible_ploidy_is_accepted(tmp_path: Path) -> None:
    path = write(tmp_path, "a.txt", ASCAT)
    assert load_profile(path, GenomeBuild.GRCH38, ploidy=0.4).ploidy == 0.4


def test_segments_file_too_large_once_unpacked_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    text = ASCAT + "#" * 5000
    path = tmp_path / "x.tsv.gz"
    path.write_bytes(gzip.compress(text.encode()))
    monkeypatch.setattr("onca.ingest.unpack.MAX_UNPACKED_BYTES", 4000)
    with pytest.raises(InputError, match="larger than 1 GB once unpacked"):
        load_profile(path, GenomeBuild.GRCH38)
