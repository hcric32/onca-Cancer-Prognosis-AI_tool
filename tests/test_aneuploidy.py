"""Tests for arm-level aneuploidy tool."""

import pytest

from onca.annotation import arms
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.tools.aneuploidy import AneuploidyTool, overlap
from onca.tools.base import ToolStatus, execute_tool
from tests.helpers import SegmentSpec, make_profile, uniform_profile

B = GenomeBuild.GRCH38


def arm_profile(cn_by_arm: dict[str, float], default: float = 2.0, ploidy: float | None = None):
    specs: list[SegmentSpec] = []
    for a in arms(B):
        cn = cn_by_arm.get(a.name, default)
        specs.append((a.chromosome, a.start, a.end, cn, None, None))
    return make_profile(specs, ploidy=ploidy)


def test_overlap() -> None:
    assert overlap(1, 100, 50, 60) == 11 and overlap(1, 10, 11, 20) == 0


def test_diploid_genome_scores_zero() -> None:
    r = execute_tool(AneuploidyTool(), uniform_profile(1, 1))
    assert r.status is ToolStatus.OK
    assert r.data["score"] == 0 and r.data["arms_called"] == 39
    assert set(r.data["calls"].values()) == {"neutral"}


def test_gains_and_losses_are_called() -> None:
    r = execute_tool(AneuploidyTool(), arm_profile({"8q": 3, "13q": 1, "20q": 4}))
    assert r.data["calls"]["8q"] == "gain" and r.data["calls"]["13q"] == "loss"
    assert r.data["score"] == 3
    assert r.data["gained_arms"] == ["8q", "20q"] and r.data["lost_arms"] == ["13q"]
    assert "8q" in r.summary and "13q" in r.summary


# Review Focus 1: relative to a WGD baseline
def test_tetraploid_baseline() -> None:
    r = execute_tool(AneuploidyTool(), arm_profile({"8q": 6, "13q": 2}, default=4.0))
    assert r.data["calls"]["1p"] == "neutral"
    assert r.data["calls"]["8q"] == "gain" and r.data["calls"]["13q"] == "loss"


def test_partial_arm_alteration_is_not_called() -> None:
    a = next(x for x in arms(B) if x.name == "5p")
    mid = a.start + a.length // 2
    specs: list[SegmentSpec] = [
        (x.chromosome, x.start, x.end, 2.0, None, None) for x in arms(B) if x.name != "5p"
    ] + [("5", a.start, mid, 3.0, None, None), ("5", mid + 1, a.end, 2.0, None, None)]
    r = execute_tool(AneuploidyTool(), make_profile(specs))
    assert r.data["calls"]["5p"] == "not_called"


# Review Focus 2: sparse coverage
def test_low_coverage_arm_is_not_called_and_flagged() -> None:
    specs: list[SegmentSpec] = [("1", 1, 1_000_000, 3.0, None, None)] + [
        (c, 1, chromosome_length(B, c), 2.0, None, None) for c in AUTOSOMES if c != "1"
    ]
    r = execute_tool(AneuploidyTool(), make_profile(specs))
    assert r.data["calls"]["1p"] == "not_called" and r.data["calls"]["1q"] == "not_called"
    only_chr1 = make_profile([("1", 1, 100_000_000, 3.0, None, None)])  # most of 1p, no 1q
    r2 = execute_tool(AneuploidyTool(), only_chr1)
    assert "few_arms_called" in r2.qc_flags


def test_caller_ploidy_overrides_segment_estimate() -> None:
    # All arms at CN=3, so segment-estimated baseline would be 3 (all neutral).
    # But caller supplies ploidy=2.0, so baseline=2, making all arms gains.
    r_with_ploidy = execute_tool(AneuploidyTool(), arm_profile({}, default=3.0, ploidy=2.0))
    assert r_with_ploidy.data["calls"]["1p"] == "gain"
    assert all(c == "gain" for c in r_with_ploidy.data["calls"].values())
    assert r_with_ploidy.data["score"] == 39

    # Same profile without caller ploidy: segments estimate baseline=3, all neutral.
    r_without_ploidy = execute_tool(AneuploidyTool(), arm_profile({}, default=3.0))
    assert r_without_ploidy.data["calls"]["1p"] == "neutral"
    assert all(c == "neutral" for c in r_without_ploidy.data["calls"].values())
    assert r_without_ploidy.data["score"] == 0


def _partly_gained_5p(numerator: int, denominator: int) -> tuple[dict[str, str], int, int]:
    """5p with exactly numerator/denominator of its length at CN 3 (baseline 2), rest CN 2.

    Arm lengths come from arms() and the gained length is an exact integer fraction of the
    arm (asserted), so gained / arm.length lands exactly on the boundary being tested.
    """
    a = next(x for x in arms(B) if x.name == "5p")
    gained = a.length * numerator // denominator
    assert gained * denominator == a.length * numerator, "5p length must divide exactly"
    specs: list[SegmentSpec] = [
        (x.chromosome, x.start, x.end, 2.0, None, None) for x in arms(B) if x.name != "5p"
    ] + [
        ("5", a.start, a.start + gained - 1, 3.0, None, None),
        ("5", a.start + gained, a.end, 2.0, None, None),
    ]
    r = execute_tool(AneuploidyTool(), make_profile(specs, ploidy=2.0))
    return r.data["calls"], gained, a.length


@pytest.mark.parametrize(
    ("numerator", "denominator", "expected"),
    [
        (4, 5, "gain"),  # exactly 80% gained: >= ARM_ALTERED
        (799, 1000, "not_called"),  # 79.9%: between the neutral and altered thresholds
        (1, 5, "not_called"),  # exactly 20% altered is not neutral (< ARM_NEUTRAL required)
        (199, 1000, "neutral"),  # 19.9%
    ],
)
def test_arm_call_boundaries(numerator: int, denominator: int, expected: str) -> None:
    calls, gained, length = _partly_gained_5p(numerator, denominator)
    assert gained / length == numerator / denominator
    assert calls["5p"] == expected


# TOOL-3: nothing measured is not a real zero
def test_no_arm_with_enough_coverage_is_skipped_not_scored_zero() -> None:
    sparse = make_profile([(c, 30_000_001, 32_000_000, 2.0, 1.0, 1.0) for c in AUTOSOMES])
    r = execute_tool(AneuploidyTool(), sparse)
    assert r.status is ToolStatus.SKIPPED and r.data == {}
    assert r.reason is not None
    assert "No chromosome arm could be called" in r.reason
    assert "0 of 39 arms have segments over at least 50% of their length" in r.reason


def test_one_callable_arm_is_still_scored() -> None:
    a = next(x for x in arms(B) if x.name == "8q")
    r = execute_tool(AneuploidyTool(), make_profile([("8", a.start, a.end, 2.0, None, None)]))
    assert r.status is ToolStatus.OK
    assert r.data["score"] == 0 and r.data["arms_called"] == 1
    assert "0 of 1 callable chromosome arms" in r.summary


# TST-02. Pins today's rule: shares are of the FULL arm length, not of its covered part.
def test_arm_shares_use_the_full_arm_length() -> None:
    a = next(x for x in arms(B) if x.name == "8q")
    covered = a.length * 6 // 10
    r = execute_tool(
        AneuploidyTool(),
        make_profile(
            [("8", a.start, a.start + covered - 1, 3.0, None, None), *_others("8q")], ploidy=2.0
        ),
    )
    # Every covered base is gained, but that is only 60% of the arm (80% is needed).
    assert r.data["calls"]["8q"] == "not_called"
    assert r.data["score"] == 0


def _others(skip: str) -> list[SegmentSpec]:
    return [(x.chromosome, x.start, x.end, 2.0, None, None) for x in arms(B) if x.name != skip]


def test_arm_covered_over_exactly_half_can_be_called() -> None:
    a = next(x for x in arms(B) if x.name == "8q")
    assert a.length == 97_938_636  # even, so half is exact
    half = 48_969_318

    def call(length: int) -> str:
        specs: list[SegmentSpec] = [("8", a.start, a.start + length - 1, 2.0, None, None)]
        r = execute_tool(AneuploidyTool(), make_profile(specs + _others("8q")))
        return str(r.data["calls"]["8q"])

    assert call(half) == "neutral"
    assert call(half - 1) == "not_called"


def test_segment_exactly_half_a_copy_from_baseline_counts() -> None:
    r = execute_tool(AneuploidyTool(), arm_profile({"8q": 2.5, "13q": 1.5}, ploidy=2.0))
    assert r.data["calls"]["8q"] == "gain" and r.data["calls"]["13q"] == "loss"


def test_well_covered_arms_all_altered_in_part_keep_their_score() -> None:
    """Every arm half gained, half unaltered: measured, so the score of 0 stands."""
    specs: list[SegmentSpec] = []
    for a in arms(B):
        mid = a.start + a.length // 2
        specs += [
            (a.chromosome, a.start, mid, 3.0, None, None),
            (a.chromosome, mid + 1, a.end, 2.0, None, None),
        ]
    r = execute_tool(AneuploidyTool(), make_profile(specs, ploidy=2.0))
    assert r.status is ToolStatus.OK
    assert r.data["score"] == 0 and r.data["arms_called"] == 0
    assert "few_arms_called" in r.qc_flags
