from __future__ import annotations

import pytest

from onca.subclonal.convert import join_segments, join_with_overlap, nrpcc
from tests.helpers import make_profile
from tests.subclonal.helpers import mutations, profile


def test_join_drops_unsegmented_and_zero_cn() -> None:
    prof = make_profile(
        [("1", 1, 5000, 2.0, 1.0, 1.0), ("1", 5001, 9000, 0.0, 0.0, 0.0)], purity=0.5
    )
    ms = mutations(10, start=4996)  # 4996-5005: 5 in the CN-2 segment, 5 in the CN-0 one
    ms2 = mutations(2, start=20_000)  # no segment at all
    both = ms.model_copy(update={"snvs": ms.snvs + ms2.snvs})
    table, notes = join_segments(both, prof)
    assert len(table) == 5
    assert "Dropped 2 SNVs: not inside any copy-number segment." in notes
    assert "Dropped 5 SNVs: inside a segment with total copy number 0." in notes
    assert {"chromosome", "position", "major_cn", "minor_cn", "tumour_content"} <= set(
        table.columns
    )
    assert table["tumour_content"].eq(0.5).all()


def test_chr_prefix_mismatch_still_joins() -> None:
    ms = mutations(20, chrom="1")
    prof = profile(chrom="chr1")  # segments say chr1, SNVs say 1
    table, notes = join_segments(ms, prof)
    assert len(table) == 20
    assert notes == []
    table2, _ = join_segments(
        mutations(20, chrom="1"), make_profile([("1", 1, 200_000_000, 2.0, 1.0, 1.0)], purity=0.5)
    )
    assert len(table2) == 20


def test_low_overlap_note() -> None:
    prof = make_profile([("1", 1, 1100, 2.0, 1.0, 1.0)], purity=0.5)
    ms = mutations(10, start=1000)  # 1000-1009: 10 in; add 30 outside
    far = mutations(30, start=50_000)
    both = ms.model_copy(update={"snvs": ms.snvs + far.snvs})
    table, notes = join_segments(both, prof)
    assert len(table) == 10
    assert (
        "Only 25% of SNVs fall inside the copy-number segments; check that both files are "
        "from the same tumour and genome build." in notes
    )


def test_no_low_overlap_note_at_half() -> None:
    prof = make_profile([("1", 1, 1100, 2.0, 1.0, 1.0)], purity=0.5)
    ms = mutations(10, start=1000)
    far = mutations(10, start=50_000)
    _, notes = join_segments(ms.model_copy(update={"snvs": ms.snvs + far.snvs}), prof)
    assert not any(n.startswith("Only") for n in notes)


def test_snvs_in_segments_without_alleles_are_dropped_and_counted() -> None:
    # EVO-1: 1-5000 has alleles, 5001-9000 only a total. 4996-5005: 5 kept, 5 dropped. The
    # dropped ones do lie inside a segment, so they are not "not inside any segment".
    prof = make_profile(
        [("1", 1, 5000, 3.0, 2.0, 1.0), ("1", 5001, 9000, 3.0, None, None)], purity=0.5
    )
    table, notes = join_segments(mutations(10, start=4996), prof)
    assert table["position"].tolist() == [4996, 4997, 4998, 4999, 5000]
    assert table["major_cn"].tolist() == [2] * 5
    assert table["minor_cn"].tolist() == [1] * 5
    assert notes == ["Dropped 5 SNVs: their segment has no major and minor copy number."]


def test_total_only_segments_join_no_snv() -> None:
    prof = make_profile([("1", 1, 200_000_000, 3.0, None, None)], purity=0.5)
    table, notes, overlap = join_with_overlap(mutations(5), prof)
    assert len(table) == 0
    assert notes == ["Dropped 5 SNVs: their segment has no major and minor copy number."]
    assert overlap == 1.0  # every SNV is inside a segment: not a sign of a wrong file


def test_nrpcc_formula() -> None:
    table, _ = join_segments(mutations(5, depth=40), profile(purity=0.5))
    assert nrpcc(table, 0.5, 2.0) == pytest.approx(10.0)  # 40 * 0.5 / (1 + 1)
