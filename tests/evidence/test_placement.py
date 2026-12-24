from typing import Any

import pytest

from onca.evidence.bundle import EvidenceError
from onca.evidence.model import Finding
from onca.evidence.placement import (
    check_gene_homes,
    gene_arm,
    other_genes_findings,
    place_genes,
    place_regions,
    unchanged_genes_finding,
)
from onca.evidence.segments import segments_table
from tests.helpers import make_profile

ARMS = [
    {"arm": "1p", "chromosome": "1", "start": 1, "end": 1000, "call": "gain"},
    {"arm": "1q", "chromosome": "1", "start": 1001, "end": 2000, "call": "loss"},
    {"arm": "8p", "chromosome": "8", "start": 1, "end": 1000, "call": "loss"},
    {"arm": "8q", "chromosome": "8", "start": 1001, "end": 2000, "call": "gain"},
    {"arm": "17p", "chromosome": "17", "start": 1, "end": 1000, "call": "not_called"},
]
FINDINGS = [
    Finding(id="arm:1p", title="1p", tool="aneuploidy", call="gain"),
    Finding(id="arm:1q", title="1q", tool="aneuploidy", call="loss"),
    Finding(id="arm:17p", title="17p", tool="aneuploidy", call="not_called"),
]


def _gene(symbol: str, chromosome: str, start: int, end: int, state: str, **kw: Any) -> dict:
    return {
        "symbol": symbol,
        "chromosome": chromosome,
        "start": start,
        "end": end,
        "state": state,
        "region_id": None,
        "partial": False,
        **kw,
    }


def _place(genes: list[dict], regions: list[dict] | None = None, segments=()) -> list[dict]:
    return place_genes(genes, ARMS, regions or [], list(segments), FINDINGS)


def test_gene_arm_by_midpoint() -> None:
    assert gene_arm(_gene("A", "1", 990, 1010, "gain"), ARMS) == "1p"
    assert gene_arm(_gene("A", "1", 3000, 3100, "gain"), ARMS) is None


def test_gene_across_the_arm_boundary_follows_its_midpoint_not_its_start() -> None:
    # 1p ends at 1000. The gene starts on 1p (980), but its midpoint (1005) is on 1q.
    assert gene_arm(_gene("A", "1", 980, 1030, "gain"), ARMS) == "1q"


def test_gene_on_called_arm_goes_to_arm() -> None:
    (row,) = _place([_gene("A", "1", 100, 200, "gain")])
    assert row["arm"] == "1p" and row["arm_call"] == "gain" and row["shown_in"] == "arm:1p"


def test_gene_in_region_goes_to_region() -> None:
    (row,) = _place([_gene("A", "1", 100, 200, "amplification", region_id="amplification-1-100")])
    assert row["shown_in"] == "region:amplification-1-100"


def test_gene_on_uncalled_arm_goes_to_other() -> None:
    (row,) = _place([_gene("TP53", "17", 100, 200, "loss")])
    assert row["shown_in"] == "genes_other:17"


def test_gene_against_arm_direction_goes_to_other() -> None:
    (row,) = _place([_gene("A", "1", 1100, 1200, "gain")])  # gain on a lost arm
    assert row["shown_in"] == "genes_other:1"


def test_gene_without_arm_row_goes_to_other() -> None:
    (row,) = _place([_gene("B", "X", 100, 200, "gain")])
    assert row["arm"] == "" and row["shown_in"] == "genes_other:X"


def test_neutral_gene_has_no_home() -> None:
    rows = _place(
        [
            _gene("A", "1", 100, 200, "neutral"),
            _gene("B", "1", 100, 200, "not_assessed"),
            _gene("C", "1", 100, 200, "not_covered"),
        ]
    )
    assert [r["shown_in"] for r in rows] == ["", "", ""]


def _region(segment_ids: list[str], start: int, end: int, rtype: str = "amplification") -> dict:
    return {
        "region_id": f"{rtype}-8-{start}",
        "type": rtype,
        "chromosome": "8",
        "start": start,
        "end": end,
        "segment_ids": segment_ids,
    }


def _segs(cns: list[float]) -> list[dict]:
    prof = make_profile(
        [("8", 500 + i * 1000, 1499 + i * 1000, cn, None, None) for i, cn in enumerate(cns)]
    )
    return segments_table(prof, 2, 2.0)


def test_region_arms_and_calls() -> None:
    segs = _segs([4, 4])
    (r,) = place_regions([_region(["seg00000", "seg00001"], 500, 2499)], ARMS, segs)
    assert r["arms"] == "8p;8q" and r["arm_calls"] == "loss;gain"


def test_region_peaks() -> None:
    segs = _segs([4, 4, 6, 4, 5])
    ids = [s["segment_id"] for s in segs]
    (r,) = place_regions([_region(ids, 500, 5499)], ARMS, segs)
    assert r["base_cn"] == "4.00"
    assert r["peaks"] == "seg00002:6.00;seg00004:5.00"


def test_no_peaks_when_flat() -> None:
    segs = _segs([4, 4, 4])
    ids = [s["segment_id"] for s in segs]
    (r,) = place_regions([_region(ids, 500, 3499)], ARMS, segs)
    assert r["peaks"] == ""


def test_no_peaks_for_deep_deletion() -> None:
    segs = _segs([0, 0, 1.5])
    ids = [s["segment_id"] for s in segs]
    (r,) = place_regions([_region(ids, 500, 3499, "deep_deletion")], ARMS, segs)
    assert r["peaks"] == ""


def test_partial_gene_share() -> None:
    prof = make_profile([("1", 1, 900, 0.0, None, None), ("1", 901, 1000, 1.0, None, None)])
    segs = segments_table(prof, 2, 2.0)
    (row,) = _place([_gene("G", "1", 1, 1000, "deep_deletion", partial=True)], segments=segs)
    assert row["state_share"] == pytest.approx(0.9) and row["other_cn"] == "1.00"


def test_single_segment_gene_share() -> None:
    segs = segments_table(make_profile([("1", 1, 1000, 3.0, None, None)]), 2, 2.0)
    (row,) = _place([_gene("G", "1", 100, 200, "gain")], segments=segs)
    assert row["state_share"] == pytest.approx(1.0) and row["other_cn"] == ""


def test_other_genes_finding_per_chromosome() -> None:
    rows = _place(
        [
            _gene("TP53", "17", 100, 200, "loss"),
            _gene("X1", "17", 300, 400, "gain"),
            _gene("A", "1", 100, 200, "gain"),
        ]
    )
    fs = other_genes_findings(rows)
    assert [f.id for f in fs] == ["genes_other:17"]
    f = fs[0]
    assert f.value == 2 and f.display == "2" and f.title == "Other changed genes on chr17"
    assert f.evidence[0].keys == ["TP53", "X1"]
    assert f.validation.method == "not_validated"


def test_unchanged_genes_display() -> None:
    genes = [_gene(f"G{i}", "1", 1, 2, "neutral", shown_in="") for i in range(618)]
    genes += [_gene("N1", "X", 1, 2, "not_assessed"), _gene("N2", "2", 1, 2, "not_covered")]
    f = unchanged_genes_finding(genes)
    assert f.id == "genes_unchanged" and f.value == 618
    assert f.display.startswith(
        "618 of 620 with no copy-number change detected at segment resolution"
    )
    assert "2 not assessed" in f.display
    assert f.validation.method == "not_applicable"


def test_check_gene_homes_fails_on_planted_gap() -> None:
    genes = [
        _gene("TP53", "17", 1, 2, "loss", shown_in=""),
        _gene("A", "1", 1, 2, "gain", shown_in="arm:1p"),
    ]
    with pytest.raises(EvidenceError, match="TP53") as e:
        check_gene_homes(genes, FINDINGS)
    assert e.value.kind == "damaged"


def test_check_gene_homes_fails_on_unknown_finding() -> None:
    genes = [_gene("A", "1", 1, 2, "gain", shown_in="arm:9p")]
    with pytest.raises(EvidenceError, match="A"):
        check_gene_homes(genes, FINDINGS)


def test_check_gene_homes_passes() -> None:
    genes = [
        _gene("A", "1", 1, 2, "gain", shown_in="arm:1p"),
        _gene("N", "1", 1, 2, "neutral", shown_in=""),
    ]
    check_gene_homes(genes, FINDINGS)


def test_segments_above_ploidy() -> None:
    prof = make_profile([("1", 1, 1000, 4.1, None, None)])
    assert segments_table(prof, 2, 2.0)[0]["above_ploidy"] == "2.10"
