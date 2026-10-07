import pytest

from onca.annotation import gene_panel
from onca.genome import GenomeBuild
from onca.tools.gene_cn import GeneCnTool
from tests.helpers import make_profile


def _gene(sym: str):  # type: ignore[no-untyped-def]
    return next(g for g in gene_panel(GenomeBuild.GRCH38) if g.gene == sym)


def _amplicon_profile():  # type: ignore[no-untyped-def]
    genes = [_gene(s) for s in ("CCND1", "FGF19", "FGF3", "FGF4")]
    lo, hi = min(g.start for g in genes) - 1000, max(g.end for g in genes) + 1000
    mid = (lo + hi) // 2
    return make_profile(
        [
            ("11", 1, lo - 1, 2.0, 1.0, 1.0),
            ("11", lo, mid, 9.0, 8.0, 1.0),  # two adjacent amplified segments
            ("11", mid + 1, hi, 10.0, 9.0, 1.0),
            ("11", hi + 1, 135_000_000, 2.0, 1.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ]
    )


def test_adjacent_amplified_segments_merge_into_one_region_with_genes() -> None:
    out = GeneCnTool().run(_amplicon_profile(), {})
    regs = [r for r in out.evidence.regions if r["type"] == "amplification"]
    assert len(regs) == 1
    assert {"CCND1", "FGF19", "FGF3", "FGF4"} <= set(regs[0]["genes"])
    assert regs[0]["peak_cn"] == 10.0 and len(regs[0]["segment_ids"]) == 2
    rid = regs[0]["region_id"]
    assert rid.startswith("amplification-11-")
    ccnd1 = next(g for g in out.evidence.genes if g["symbol"] == "CCND1")
    assert ccnd1["region_id"] == rid and ccnd1["state"] == "amplification"
    assert ccnd1["margin"] > 0


def test_gap_splits_regions() -> None:
    prof = make_profile(
        [
            ("11", 1000, 2000, 9.0, 8.0, 1.0),
            ("11", 2100, 3000, 9.0, 8.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ]
    )
    out = GeneCnTool().run(prof, {})
    assert len([r for r in out.evidence.regions if r["type"] == "amplification"]) == 2


def test_gain_exactly_on_cutoff_has_zero_margin() -> None:
    g = _gene("MYC")
    prof = make_profile(
        [
            ("8", 1, 145_000_000, 2.5, 2.0, 0.5),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
            ("3", 1, 198_000_000, 2.0, 1.0, 1.0),
        ]
    )
    out = GeneCnTool().run(prof, {})
    row = next(r for r in out.evidence.genes if r["symbol"] == g.gene)
    assert row["state"] == out.data["genes"]["MYC"]["state"] == "gain"
    assert row["margin"] == pytest.approx(0.0) and row["borderline"] is True


def test_gene_findings_match_data_and_full_precision() -> None:
    out = GeneCnTool().run(_amplicon_profile(), {})
    by_id = {f.id: f for f in out.evidence.findings}
    assert len([i for i in by_id if i.startswith("gene:")]) == len(out.data["genes"])
    for sym, info in out.data["genes"].items():
        assert by_id[f"gene:{sym}"].call == info["state"]
    amp = {r["symbol"] for r in out.evidence.genes if r["state"] == "amplification"}
    assert amp == set(out.data["amplified"])
    assert any(i.startswith("region:amplification-11-") for i in by_id)


def test_not_covered_gene_has_no_margin() -> None:
    out = GeneCnTool().run(_amplicon_profile(), {})
    row = next(r for r in out.evidence.genes if r["state"] == "not_covered")
    assert row["margin"] is None and row["copy_number"] is None
    f = next(f for f in out.evidence.findings if f.id == f"gene:{row['symbol']}")
    assert f.status == "ok" and f.call == "not_covered" and f.value is None
    assert f.display == "not covered" and f.margin is None


def test_deep_deletion_margin_and_region() -> None:
    g = _gene("CDKN2A")
    prof = make_profile(
        [
            ("9", 1, g.start - 1, 2.0, 1.0, 1.0),
            ("9", g.start, g.end, 0.1, 0.1, 0.0),
            ("9", g.end + 1, 138_000_000, 2.0, 1.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ]
    )
    out = GeneCnTool().run(prof, {})
    row = next(r for r in out.evidence.genes if r["symbol"] == "CDKN2A")
    assert row["state"] == "deep_deletion" and row["min_cn"] == pytest.approx(0.1)
    assert row["margin"] == pytest.approx(0.4)
    reg = next(r for r in out.evidence.regions if r["type"] == "deep_deletion")
    assert row["region_id"] == reg["region_id"] and reg["peak_cn"] == pytest.approx(0.1)
    f = next(f for f in out.evidence.findings if f.id == "gene:CDKN2A")
    assert f.threshold == 0.5 and f.margin_units == "copies"
    assert [p.table for p in f.evidence] == ["genes", "segments"]


def test_sex_chromosome_gene_not_assessed_has_no_margin() -> None:
    g = _gene("KDM6A")
    prof = make_profile(
        [
            ("X", g.start - 10, g.end + 10, 1.0, 1.0, 0.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ]
    )
    out = GeneCnTool().run(prof, {})
    row = next(r for r in out.evidence.genes if r["symbol"] == "KDM6A")
    assert row["state"] == "not_assessed" and row["margin"] is None
    assert row["borderline"] is None


def test_custom_cutoff_is_noted_in_rule() -> None:
    out = GeneCnTool().run(_amplicon_profile(), {"gene.amp_ploidy_factor": 3.0})
    f = next(f for f in out.evidence.findings if f.id == "gene:CCND1")
    assert "custom; standard 2" in f.rule and f.call == "amplification"


def test_region_id_only_for_genes_in_the_regions_state() -> None:
    g = _gene("CCND1")
    half = (g.start + g.end) // 2
    prof = make_profile(
        [
            ("11", 1, g.start - 1001, 2.0, 1.0, 1.0),
            ("11", g.start - 1000, half, 9.0, 8.0, 1.0),
            ("11", half + 1, 135_000_000, 2.0, 1.0, 1.0),
            ("2", 1, 240_000_000, 2.0, 1.0, 1.0),
        ]
    )
    out = GeneCnTool().run(prof, {})
    reg = next(r for r in out.evidence.regions if r["type"] == "amplification")
    row = next(r for r in out.evidence.genes if r["symbol"] == "CCND1")
    assert "CCND1" in reg["genes"]
    assert row["state"] == "gain" and row["region_id"] is None
    kinds = {r["region_id"]: r["type"] for r in out.evidence.regions}
    for r in out.evidence.genes:
        if r["state"] in ("amplification", "deep_deletion"):
            assert kinds[r["region_id"]] == r["state"]
        else:
            assert r["region_id"] is None
