from pathlib import Path

import pytest

from onca.compare.match import (
    ARM_BASELINE_CAVEAT,
    PURITY_CAVEAT,
    SEGMENTED_CAVEAT,
    compare_calls,
    compare_pair,
    incomparable,
    unsteady,
)
from onca.compare.model import Comparison, Kind
from onca.compare.tumourset import load_tumour_set
from onca.evidence.model import Finding, Sensitivity, Source
from tests.compare.helpers import analysed

HOLDS = Sensitivity(status="holds", tested=["ploidy 2.1"])


def finding(call: str, **kw: object) -> Finding:
    fields: dict[str, object] = {
        "id": "arm:17p",
        "title": "Arm 17p",
        "tool": "aneuploidy",
        "tool_version": "1",
        "call": call,
        "value": call,
        "display": call,
        "margin": 0.3,
        "margin_units": "fraction of arm length",
        "borderline": False,
        "sensitivity": HOLDS,
    }
    return Finding(**{**fields, **kw})  # type: ignore[arg-type]


def cmp(fa: Finding | None, fb: Finding | None, kind: Kind = "arm") -> Comparison:
    return compare_calls(kind, "17p", "Arm 17p", fa, fb, "p", "m", "0.1.0", "0.1.0")


def test_same_event_is_shared_and_clear() -> None:
    c = cmp(finding("loss"), finding("loss"))
    assert (c.verdict, c.only_in, c.event, c.confidence) == ("shared", None, True, "clear")


def test_two_neutral_calls_are_shared_but_not_an_event() -> None:
    c = cmp(finding("neutral"), finding("neutral"))
    assert (c.verdict, c.event) == ("shared", False)


def test_event_against_neutral_is_only_in_that_tumour() -> None:
    assert cmp(finding("neutral"), finding("gain")).only_in == "m"
    c = cmp(finding("loss"), finding("neutral"))
    assert (c.verdict, c.only_in, c.event) == ("only_in", "p", True)


def test_two_different_events_are_different() -> None:
    c = cmp(finding("gain"), finding("loss"))
    assert (c.verdict, c.only_in) == ("different", None)


def test_wgd_uses_yes_and_no() -> None:
    c = cmp(finding("no", id="wgd"), finding("yes", id="wgd"), kind="wgd")
    assert (c.verdict, c.only_in) == ("only_in", "m")


@pytest.mark.parametrize(
    ("change", "word"),
    [
        ({"borderline": True}, "borderline margin"),
        ({"sensitivity": Sensitivity(status="changes", changed_at=["ploidy 2.4"])}, "changes"),
        ({"sensitivity": Sensitivity(status="not_checked", note="x")}, "not checked"),
    ],
)
def test_an_unsteady_side_makes_the_verdict_borderline(
    change: dict[str, object], word: str
) -> None:
    c = cmp(finding("neutral"), finding("gain", **change))
    assert c.verdict == "only_in" and c.confidence == "borderline"
    assert c.reason.startswith("m: ") and word in c.reason
    assert c.b.unsteady is not None and c.a.unsteady is None
    assert unsteady(finding("gain")) is None


@pytest.mark.parametrize("call", ["not_called", "not_assessed", "not_covered"])
def test_unassessed_calls_give_not_assessed(call: str) -> None:
    c = cmp(finding("gain"), finding(call))
    assert (c.verdict, c.confidence) == ("not_assessed", None)
    assert "m" in c.reason


def test_missing_or_failed_findings_give_not_assessed_with_the_reason() -> None:
    assert cmp(finding("gain"), None).verdict == "not_assessed"
    failed = finding("gain", status="skipped", reason="no allele-specific copy number")
    c = cmp(finding("gain"), failed)
    assert c.verdict == "not_assessed" and "no allele-specific copy number" in c.reason


def test_different_parameters_are_not_comparable() -> None:
    custom = finding(
        "gain", source=Source(input_columns=[], citation="", params={"arm.altered_fraction": 0.7})
    )
    c = cmp(finding("gain"), custom)
    assert (c.verdict, c.confidence) == ("not_comparable", None)
    assert "arm.altered_fraction" in c.reason


def test_different_versions_are_not_comparable() -> None:
    assert incomparable(finding("gain"), finding("gain"), "0.1.0", "0.2.0") is not None
    other_tool = finding("gain", tool_version="2")
    assert "aneuploidy" in (incomparable(finding("gain"), other_tool, "0.1.0", "0.1.0") or "")
    assert incomparable(finding("gain"), finding("gain"), "0.1.0", "0.1.0") is None


def test_pair_of_identical_tumours_shares_everything(tmp_path: Path) -> None:
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("b", analysed(tmp_path, "b"))], None, False
    )
    pair = compare_pair(*ts.pairs()[0], 0.5)
    assert {c.verdict for c in pair.comparisons} <= {"shared", "not_assessed"}
    kinds = {c.kind for c in pair.comparisons}
    assert kinds == {"wgd", "arm", "gene", "region"}
    regions = [c for c in pair.comparisons if c.kind == "region"]
    assert len(regions) == 2 and all(c.verdict == "shared" for c in regions)
    assert pair.caveats[:3] == [SEGMENTED_CAVEAT, PURITY_CAVEAT, ARM_BASELINE_CAVEAT]
    ploidy = next(v for v in pair.values if v.key == "ploidy")
    assert ploidy.difference == 0.0 and ploidy.a_display == ploidy.b_display


def test_every_finding_gets_exactly_one_verdict(tmp_path: Path) -> None:
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("b", analysed(tmp_path, "b"))], None, False
    )
    a, b = ts.pairs()[0]
    pair = compare_pair(a, b, 0.5)
    for t, side in ((a, "a"), (b, "b")):
        wanted = sorted(
            i for i in t.findings() if i == "wgd" or i.split(":")[0] in ("arm", "gene", "region")
        )
        got = sorted(i for c in pair.comparisons for i in getattr(c, side).finding_ids)
        assert got == wanted


def test_a_tumour_without_regions_compares(tmp_path: Path) -> None:
    from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length

    flat = [(c, 1, chromosome_length(GenomeBuild.GRCH38, c), 2.0, 1.0, 1.0) for c in AUTOSOMES]
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("flat", analysed(tmp_path, "flat", flat))], None, False
    )
    pair = compare_pair(*ts.pairs()[0], 0.5)
    regions = [c for c in pair.comparisons if c.kind == "region"]
    assert [c.verdict for c in regions] == ["only_in", "only_in"]
    assert {c.only_in for c in regions} == {"a"}
    both_flat = load_tumour_set(
        [("x", analysed(tmp_path, "x", flat)), ("y", analysed(tmp_path, "y", flat))], None, False
    )
    kinds = [c for c in compare_pair(*both_flat.pairs()[0], 0.5).comparisons if c.kind == "region"]
    assert not kinds


def test_a_tumour_without_alleles_has_wgd_not_assessed(tmp_path: Path) -> None:
    from tests.compare.helpers import base_specs

    bare = [(c, s, e, t, None, None) for c, s, e, t, _, _ in base_specs()]
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("bare", analysed(tmp_path, "bare", bare))], None, False
    )
    pair = compare_pair(*ts.pairs()[0], 0.5)
    wgd = next(c for c in pair.comparisons if c.kind == "wgd")
    assert wgd.verdict == "not_assessed" and "bare" in wgd.reason
    assert any(c.kind == "arm" and c.verdict == "shared" for c in pair.comparisons)


def test_custom_parameters_touch_only_the_affected_tool(tmp_path: Path) -> None:
    ts = load_tumour_set(
        [
            ("a", analysed(tmp_path, "a")),
            ("b", analysed(tmp_path, "b", params={"arm.altered_fraction": 0.7})),
        ],
        None,
        False,
    )
    pair = compare_pair(*ts.pairs()[0], 0.5)
    by_kind = {
        k: {c.verdict for c in pair.comparisons if c.kind == k} for k in ("arm", "gene", "wgd")
    }
    assert by_kind["arm"] == {"not_comparable"}
    assert "not_comparable" not in by_kind["gene"] | by_kind["wgd"]
    score = next(v for v in pair.values if v.key == "aneuploidy_score")
    assert score.difference is None and "not comparable" in score.note
