from pathlib import Path

import pytest

from onca.compare.match import (
    ARM_BASELINE_CAVEAT,
    LOH_CAVEAT,
    PURITY_CAVEAT,
    SEGMENTED_CAVEAT,
    compare_calls,
    compare_pair,
    incomparable,
    unsteady,
)
from onca.compare.model import Comparison, Kind, Pair
from onca.compare.output import summary_text
from onca.compare.tumourset import Tumour, load_tumour_set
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
    assert pair.caveats == [SEGMENTED_CAVEAT, PURITY_CAVEAT, ARM_BASELINE_CAVEAT, LOH_CAVEAT]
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
    assert {c.confidence for c in regions} == {"borderline"}
    assert all(c.reason.startswith("flat: no matching region;") for c in regions)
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


def test_conditional_caveats_come_before_the_standing_ones(tmp_path: Path) -> None:
    from tests.compare.helpers import base_specs

    doubled = [
        (c, s_, e, t * 2, mj * 2 if mj is not None else None, mn * 2 if mn is not None else None)
        for c, s_, e, t, mj, mn in base_specs()
    ]
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("dbl", analysed(tmp_path, "dbl", doubled))], None, False
    )
    pair = compare_pair(*ts.pairs()[0], 0.5)
    standing = [SEGMENTED_CAVEAT, PURITY_CAVEAT, ARM_BASELINE_CAVEAT, LOH_CAVEAT]
    assert pair.caveats[-4:] == standing
    conditional = pair.caveats[:-4]
    assert any("baseline" in c for c in conditional)
    assert any("Whole-genome doubling differs" in c for c in conditional)


def test_a_failed_region_tool_gives_not_assessed_not_only_in(tmp_path: Path) -> None:
    from dataclasses import replace

    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("b", analysed(tmp_path, "b"))], None, False
    )
    a, b = ts.pairs()[0]
    kept = [f for f in b.bundle.findings if f.tool != "gene_cn"]
    kept.append(
        Finding(
            id="gene_cn",
            title="Genes",
            tool="gene_cn",
            status="failed",
            reason="evidence derivation failed",
        )
    )
    tables = {**b.bundle.tables, "regions": [], "genes": []}
    broken = replace(b, bundle=b.bundle.model_copy(update={"findings": kept, "tables": tables}))
    pair = compare_pair(a, broken, 0.5)
    regions = [c for c in pair.comparisons if c.kind == "region"]
    assert regions and all(c.verdict == "not_assessed" for c in regions)
    assert all("b: evidence derivation failed" in c.reason for c in regions)
    genes = [c for c in pair.comparisons if c.kind == "gene"]
    assert genes and all(c.verdict == "not_assessed" for c in genes)
    assert all("evidence derivation failed" in c.reason for c in genes)


def knock_out(t: Tumour, tool: str, status: str, reason: str) -> Tumour:
    """The tumour as if `tool` had been skipped or had failed: its findings and evidence rows
    are gone and one tool-level finding stands in their place, as onca analyse writes it."""
    from dataclasses import replace

    from onca.tools.base import ToolStatus

    kept = [f for f in t.bundle.findings if f.tool != tool]
    kept.append(Finding(id=tool, title=tool, tool=tool, status=status, reason=reason))  # type: ignore[arg-type]
    owned = {"aneuploidy": ("arms",), "gene_cn": ("genes", "regions")}.get(tool, ())
    tables = {**t.bundle.tables, **{name: [] for name in owned}}
    tr = dict(t.results.tool_results)
    tr[tool] = tr[tool].model_copy(update={"status": ToolStatus(status), "reason": reason})
    return replace(
        t,
        bundle=t.bundle.model_copy(update={"findings": kept, "tables": tables}),
        results=t.results.model_copy(update={"tool_results": tr}),
    )


def test_a_tool_skipped_in_both_tumours_gets_one_not_assessed_verdict(tmp_path: Path) -> None:
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("b", analysed(tmp_path, "b"))], None, False
    )
    a, b = (knock_out(t, "aneuploidy", "skipped", "no copy number") for t in ts.tumours)
    pair = compare_pair(a, b, 0.5)
    arms = [c for c in pair.comparisons if c.kind == "arm"]
    assert len(arms) == 1
    (c,) = arms
    assert (c.verdict, c.confidence, c.key) == ("not_assessed", None, "tool:aneuploidy")
    assert c.a.finding_ids == ["aneuploidy"] and c.b.finding_ids == ["aneuploidy"]
    assert "a: no copy number" in c.reason and "b: no copy number" in c.reason
    text = summary_text_of(pair)
    arms_line = next(x for x in text.splitlines() if x.startswith("Arms:"))
    assert arms_line.startswith("Arms: not assessed in a and b")
    assert "no events" not in arms_line


def test_a_tool_failed_in_one_tumour_gets_one_verdict_per_finding(tmp_path: Path) -> None:
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("b", analysed(tmp_path, "b"))], None, False
    )
    a, b = ts.tumours
    b = knock_out(b, "aneuploidy", "failed", "the tool raised an error")
    pair = compare_pair(a, b, 0.5)
    tool = [c for c in pair.comparisons if c.key == "tool:aneuploidy"]
    assert len(tool) == 1 and tool[0].verdict == "not_assessed"
    assert tool[0].a.finding_ids == [] and tool[0].b.finding_ids == ["aneuploidy"]
    assert tool[0].b.call == "not_assessed" and tool[0].a.call is None
    arms = [c for c in pair.comparisons if c.kind == "arm" and c.key != "tool:aneuploidy"]
    assert arms and all(c.verdict == "not_assessed" for c in arms)
    for t, side in ((a, "a"), (b, "b")):
        wanted = sorted(
            i
            for i, f in t.findings().items()
            if i == "wgd"
            or i.split(":")[0] in ("arm", "gene", "region")
            or (i == f.tool and f.status != "ok" and i in ("aneuploidy", "gene_cn"))
        )
        got = sorted(i for c in pair.comparisons for i in getattr(c, side).finding_ids)
        assert got == wanted
    arms_line = next(x for x in summary_text_of(pair).splitlines() if x.startswith("Arms:"))
    assert arms_line.startswith("Arms: not assessed in b")


def test_regions_not_assessed_in_one_tumour_never_read_as_no_events(tmp_path: Path) -> None:
    from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length

    flat = [(c, 1, chromosome_length(GenomeBuild.GRCH38, c), 2.0, 1.0, 1.0) for c in AUTOSOMES]
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a", flat)), ("b", analysed(tmp_path, "b"))], None, False
    )
    a, b = ts.tumours
    b = knock_out(b, "gene_cn", "failed", "annotation failed")
    pair = compare_pair(a, b, 0.5)
    regions = [c for c in pair.comparisons if c.kind == "region"]
    assert len(regions) == 1
    (r,) = regions
    assert (r.verdict, r.key) == ("not_assessed", "tool:gene_cn")
    assert "b: annotation failed" in r.reason
    genes_tool = [c for c in pair.comparisons if c.kind == "gene" and c.key == "tool:gene_cn"]
    assert len(genes_tool) == 1 and genes_tool[0].b.finding_ids == ["gene_cn"]
    assert sum("gene_cn" in c.b.finding_ids for c in pair.comparisons) == 1
    lines = summary_text_of(pair).splitlines()
    regions_line = next(x for x in lines if x.startswith("Regions:"))
    assert regions_line.startswith("Regions: not assessed in b") and "no events" not in regions_line
    genes_line = next(x for x in lines if x.startswith("Genes:"))
    assert genes_line.startswith("Genes: not assessed in b")


def test_a_value_tool_that_failed_in_both_is_listed_with_its_reason(tmp_path: Path) -> None:
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("b", analysed(tmp_path, "b"))], None, False
    )
    a, b = (knock_out(t, "loh", "failed", "loh broke") for t in ts.tumours)
    pair = compare_pair(a, b, 0.5)
    row = next(v for v in pair.values if v.key == "loh")
    assert row.a is None and row.b is None and row.difference is None
    assert "a: loh broke" in row.note and "b: loh broke" in row.note


def summary_text_of(pair: Pair) -> str:
    from onca.compare.model import ComparisonFile

    cf = ComparisonFile(
        onca_version="0",
        created_at="now",
        related=False,
        relationship="",
        baseline=None,
        params={},
        tumours=[],
        pairs=[pair],
    )
    return summary_text(cf)


def test_missing_item_uses_the_tool_level_reason() -> None:
    tool = finding("gain", id="aneuploidy", status="skipped", reason="no copy number")
    c = compare_calls(
        "arm", "17p", "Arm 17p", finding("gain"), None, "p", "m", "0.1.0", "0.1.0", None, tool
    )
    assert c.verdict == "not_assessed" and c.reason == "m: no copy number"


def test_value_pair_note_uses_the_tool_level_reason(tmp_path: Path) -> None:
    from tests.compare.helpers import base_specs

    bare = [(c, s_, e, t, None, None) for c, s_, e, t, _, _ in base_specs()]
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("bare", analysed(tmp_path, "bare", bare))], None, False
    )
    pair = compare_pair(*ts.pairs()[0], 0.5)
    loh = next(v for v in pair.values if v.key == "loh_fraction")
    assert loh.difference is None and "no result" not in loh.note and "bare" in loh.note


def test_an_explicit_default_parameter_equals_an_unset_one(tmp_path: Path) -> None:
    ts = load_tumour_set(
        [
            ("a", analysed(tmp_path, "a")),
            ("b", analysed(tmp_path, "b", params={"arm.altered_fraction": 0.8})),
        ],
        None,
        False,
    )
    pair = compare_pair(*ts.pairs()[0], 0.5)
    assert not [c for c in pair.comparisons if c.verdict == "not_comparable"]


def test_a_missing_baseline_is_stated(tmp_path: Path) -> None:
    from dataclasses import replace

    ts = load_tumour_set(
        [("p", analysed(tmp_path, "p")), ("m", analysed(tmp_path, "m"))], "p", True
    )
    p, m = ts.tumours
    rows = [{**r, "baseline": ""} for r in m.bundle.tables["segments"]]
    bare = replace(
        m, bundle=m.bundle.model_copy(update={"tables": {**m.bundle.tables, "segments": rows}})
    )
    pair = compare_pair(p, bare, 0.5)
    assert any("No baseline copy number is recorded for m" in c for c in pair.caveats)
    assert any("difference track is blank" in c for c in pair.caveats)
    assert not any("No baseline" in c for c in compare_pair(p, m, 0.5).caveats)
    from onca.compare.difference import difference_rows

    assert all(r["difference"] is None for r in difference_rows(p, bare))
