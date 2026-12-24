"""A tumour against an edited copy of itself: the comparison must report exactly the planted
change. If one of these fails, find the cause; do not loosen the assertion."""

from pathlib import Path

from onca.annotation import arms
from onca.compare.match import compare_pair
from onca.compare.model import Pair
from onca.compare.tumourset import Tumour, load_tumour_set
from onca.genome import GenomeBuild, chromosome_length
from tests.compare.helpers import AMP, analysed, base_specs
from tests.helpers import SegmentSpec

B = GenomeBuild.GRCH38


def pair_of(tmp_path: Path, edited: list[SegmentSpec]) -> tuple[Pair, Tumour, Tumour]:
    ts = load_tumour_set(
        [("orig", analysed(tmp_path, "orig")), ("edit", analysed(tmp_path, "edit", edited))],
        "orig",
        True,
    )
    a, b = ts.pairs()[0]
    return compare_pair(a, b, 0.5), a, b


def changed(pair: Pair, kind: str) -> set[tuple[str, str, str | None]]:
    """Verdicts that are not "shared". Calls not assessed in either tumour (the X-linked genes
    of these synthetic profiles) are a standing property of both, not a change."""
    return {
        (c.key, c.verdict, c.only_in)
        for c in pair.comparisons
        if c.kind == kind
        and c.verdict != "shared"
        and not (c.verdict == "not_assessed" and c.a.call == c.b.call == "not_assessed")
    }


def replace_chromosome(chrom: str, new: list[SegmentSpec]) -> list[SegmentSpec]:
    return [s for s in base_specs() if s[0] != chrom] + new


def test_an_added_arm_loss_is_the_only_arm_change(tmp_path: Path) -> None:
    p17 = next(a for a in arms(B) if a.name == "17p")
    n = chromosome_length(B, "17")
    pair, _, edit = pair_of(
        tmp_path,
        replace_chromosome(
            "17", [("17", 1, p17.end, 1.0, 1.0, 0.0), ("17", p17.end + 1, n, 2.0, 1.0, 1.0)]
        ),
    )
    assert changed(pair, "arm") == {("17p", "only_in", "edit")}
    # Both calls are far from their cutoffs and hold under sensitivity, so the verdict is
    # clear; a regression that made every verdict borderline would fail here.
    loss = next(c for c in pair.comparisons if c.kind == "arm" and c.key == "17p")
    assert (loss.confidence, loss.reason) == ("clear", "")
    assert changed(pair, "wgd") == set() and changed(pair, "region") == set()
    on_17p = {
        str(r["symbol"])
        for r in edit.bundle.tables["genes"]
        if r["chromosome"] == "17" and int(float(r["end"])) <= p17.end
    }
    genes = changed(pair, "gene")
    assert ("TP53", "only_in", "edit") in genes  # an empty set would pass the line below
    assert {key for key, _, _ in genes} <= on_17p


def test_a_removed_amplification_is_only_in_the_original(tmp_path: Path) -> None:
    n = chromosome_length(B, "11")
    pair, _, _ = pair_of(tmp_path, replace_chromosome("11", [("11", 1, n, 2.0, 1.0, 1.0)]))
    regions = changed(pair, "region")
    assert len(regions) == 1
    key, verdict, only_in = next(iter(regions))
    assert key.startswith("amplification-chr11:") and (verdict, only_in) == ("only_in", "orig")
    assert ("CCND1", "only_in", "orig") in changed(pair, "gene")
    assert changed(pair, "arm") == set() and changed(pair, "wgd") == set()


def amp_at(*pieces: tuple[int, int]) -> list[SegmentSpec]:
    """chr11 at two copies with the given stretches amplified to ten."""
    n = chromosome_length(B, "11")
    specs: list[SegmentSpec] = []
    cursor = 1
    for start, end in pieces:
        specs.append(("11", cursor, start - 1, 2.0, 1.0, 1.0))
        specs.append(("11", start, end, 10.0, 8.0, 2.0))
        cursor = end + 1
    specs.append(("11", cursor, n, 2.0, 1.0, 1.0))
    return specs


def test_a_shifted_region_is_still_shared(tmp_path: Path) -> None:
    pair, _, _ = pair_of(
        tmp_path, replace_chromosome("11", amp_at((AMP[1] + 300_000, AMP[2] + 300_000)))
    )
    assert changed(pair, "region") == set()  # 80% overlap each way


def test_a_split_region_is_shared_split(tmp_path: Path) -> None:
    pair, _, _ = pair_of(
        tmp_path,
        replace_chromosome("11", amp_at((AMP[1], AMP[1] + 299_999), (AMP[1] + 500_000, AMP[2]))),
    )
    regions = changed(pair, "region")
    assert {(v, o) for _, v, o in regions} == {("shared_split", None)}
    assert changed(pair, "gene") == set()  # CCND1 lies in the second piece


def test_a_barely_overlapping_region_is_partial(tmp_path: Path) -> None:
    pair, _, _ = pair_of(
        tmp_path, replace_chromosome("11", amp_at((AMP[2] - 499_999, AMP[2] + 1_500_000)))
    )
    assert {(v, o) for _, v, o in changed(pair, "region")} == {("partly_overlapping", None)}


def test_a_genome_doubling_changes_wgd_and_is_flagged(tmp_path: Path) -> None:
    doubled = [(c, s, e, t * 2, ma * 2, mi * 2) for c, s, e, t, ma, mi in base_specs()]  # type: ignore[operator]
    pair, _, _ = pair_of(tmp_path, doubled)
    assert changed(pair, "wgd") == {("wgd", "only_in", "edit")}
    assert changed(pair, "arm") == set() and changed(pair, "region") == set()
    assert any("baseline of 2 copies" in c for c in pair.caveats)
    assert any("Whole-genome doubling differs" in c for c in pair.caveats)


def test_swapping_the_tumours_mirrors_every_verdict(tmp_path: Path) -> None:
    n = chromosome_length(B, "11")
    ts = load_tumour_set(
        [
            ("x", analysed(tmp_path, "x")),
            ("y", analysed(tmp_path, "y", replace_chromosome("11", [("11", 1, n, 2.0, 1.0, 1.0)]))),
        ],
        None,
        False,
    )
    x, y = ts.tumours
    xy, yx = compare_pair(x, y, 0.5), compare_pair(y, x, 0.5)
    assert [(c.kind, c.key, c.verdict, c.only_in, c.confidence) for c in xy.comparisons] == [
        (c.kind, c.key, c.verdict, c.only_in, c.confidence) for c in yx.comparisons
    ]
    assert [(c.a.call, c.b.call) for c in xy.comparisons] == [
        (c.b.call, c.a.call) for c in yx.comparisons
    ]
    assert [v.difference for v in xy.values] == [
        None if v.difference is None else -v.difference for v in yx.values
    ]
