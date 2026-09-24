import pytest

from onca.capability import assess_capabilities
from onca.tools.base import ToolStatus, execute_tool
from onca.tools.genome_state import PloidyTool, WgdTool
from tests.helpers import make_profile, uniform_profile


def test_diploid_genome() -> None:
    r = execute_tool(PloidyTool(), uniform_profile(1, 1))
    assert r.status is ToolStatus.OK
    assert r.data["ploidy"] == pytest.approx(2.0)
    assert r.data["ploidy_source"] == "segments"
    assert r.data["fraction_genome_altered"] == 0.0
    assert r.data["autosomal_coverage"] == pytest.approx(1.0)


def test_doubled_genome_is_wgd() -> None:
    profile = uniform_profile(2, 2)
    assert execute_tool(PloidyTool(), profile).data["ploidy"] == pytest.approx(4.0)
    r = execute_tool(WgdTool(), profile)
    assert r.data["wgd"] is True
    assert r.data["fraction_major_cn_ge_2"] == pytest.approx(1.0)


def test_non_doubled_genome_is_not_wgd() -> None:
    assert execute_tool(WgdTool(), uniform_profile(1, 1)).data["wgd"] is False


def test_caller_ploidy_takes_precedence_and_disagreement_is_flagged() -> None:
    base = uniform_profile(1, 1)
    profile = base.model_copy(update={"ploidy": 3.1})
    r = execute_tool(PloidyTool(), profile)
    assert r.data["ploidy"] == pytest.approx(3.1)
    assert r.data["ploidy_source"] == "caller"
    assert "caller_ploidy_differs_from_segments" in r.qc_flags


def test_partial_coverage_is_flagged() -> None:
    profile = make_profile([("1", 1, 50_000_000, 2.0, 1.0, 1.0)])
    r = execute_tool(PloidyTool(), profile)
    assert "low_genome_coverage" in r.qc_flags


def test_only_sex_chromosomes_is_insufficient() -> None:
    profile = make_profile([("X", 1, 1_000_000, 1.0, 1.0, 0.0)])
    r = execute_tool(PloidyTool(), profile)
    assert r.status is ToolStatus.SKIPPED
    assert r.reason is not None and "autosom" in r.reason


def test_wgd_skipped_without_allele_specific_data() -> None:
    profile = make_profile([("1", 1, 1000, 4.0, None, None)])
    assert execute_tool(WgdTool(), profile).status is ToolStatus.SKIPPED


def test_deterministic() -> None:
    p = uniform_profile(2, 1)
    assert execute_tool(PloidyTool(), p).data == execute_tool(PloidyTool(), p).data


def test_wgd_partial_coverage_flagged() -> None:
    profile = make_profile([("1", 1, 50_000_000, 4.0, 2.0, 2.0)])
    r = execute_tool(WgdTool(), profile)
    assert "low_genome_coverage" in r.qc_flags


def test_wgd_full_coverage_not_flagged() -> None:
    profile = uniform_profile(2, 2)
    r = execute_tool(WgdTool(), profile)
    assert "low_genome_coverage" not in r.qc_flags


def test_wgd_uses_only_segments_with_known_alleles() -> None:
    doubled = uniform_profile(2, 2)
    first = doubled.segments[0]  # chr1, ~8% of the autosomal genome
    partial = doubled.model_copy(
        update={
            "segments": (
                first.model_copy(update={"major_cn": None, "minor_cn": None}),
                *doubled.segments[1:],
            )
        }
    )
    assert partial.has_allele_specific
    r = execute_tool(WgdTool(), partial)
    assert r.status is ToolStatus.OK
    assert r.data["fraction_major_cn_ge_2"] == pytest.approx(1.0)  # denominator = known only
    assert "partial_allele_specific_coverage" in r.qc_flags


def test_wgd_full_allele_data_not_flagged_partial() -> None:
    r = execute_tool(WgdTool(), uniform_profile(2, 2))
    assert "partial_allele_specific_coverage" not in r.qc_flags


def test_wgd_skip_reason_states_missing_fraction() -> None:
    profile = make_profile([("1", 1, 650, 4.0, 2.0, 2.0), ("1", 651, 1000, 4.0, None, None)])
    r = execute_tool(WgdTool(), profile)
    assert r.status is ToolStatus.SKIPPED
    assert r.reason is not None
    assert "allele-specific values are missing for 35% of the autosomal genome" in r.reason
    report = assess_capabilities(profile, [WgdTool()])
    assert "allele-specific values are missing for 35% of the autosomal genome" in (
        report.items[0].message
    )


@pytest.mark.parametrize(("doubled_bp", "borderline"), [(520, True), (480, True), (600, False)])
def test_wgd_borderline_flag(doubled_bp: int, borderline: bool) -> None:
    profile = make_profile(
        [("1", 1, doubled_bp, 2.0, 2.0, 0.0), ("1", doubled_bp + 1, 1000, 2.0, 1.0, 1.0)]
    )
    r = execute_tool(WgdTool(), profile)
    assert r.data["fraction_major_cn_ge_2"] == pytest.approx(doubled_bp / 1000)
    assert ("wgd_borderline" in r.qc_flags) is borderline
