"""A comparison never says a tumour lacks something where it was not measured or not assessed,
and never hides that a call is not validated. Synthetic tumours; expected values by hand."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest

from onca.annotation import arms
from onca.compare.match import LOH_CAVEAT, SAME_INPUT, compare_pair
from onca.compare.model import Comparison, Pair, ValuePair
from onca.compare.output import (
    build_comparison,
    comparison_tables,
    difference_text,
    status_words,
    summary_text,
)
from onca.compare.tumourset import TumourSet, load_tumour_set
from onca.evolution.model import PathEvent
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.validation_wording import PREDATES_LABELS, label_words
from tests.compare.helpers import AMP, analysed, base_specs
from tests.compare.test_evolution_pairs import _event, _reading
from tests.helpers import SegmentSpec

B = GenomeBuild.GRCH38
PARAMS = {"compare.region_overlap": 0.5}
N11 = chromosome_length(B, "11")
ARMS = {a.name: a for a in arms(B)}


def without(chrom: str, specs: list[SegmentSpec] | None = None) -> list[SegmentSpec]:
    return [s for s in (specs or base_specs()) if s[0] != chrom]


def two(a: Path, b: Path, baseline: str | None = None) -> TumourSet:
    return load_tumour_set([("A", a), ("B", b)], baseline, baseline is not None)


def pair_of(ts: TumourSet) -> Pair:
    return compare_pair(*ts.pairs()[0], 0.5)


def one(pair: Pair, kind: str, start: str = "") -> Comparison:
    """The comparison with this key, or the only one whose key starts so."""
    found = [c for c in pair.comparisons if c.kind == kind and c.key.startswith(start)]
    (c,) = [c for c in found if c.key == start] or found
    return c


def value(pair: Pair, key: str) -> ValuePair:
    return next(v for v in pair.values if v.key == key)


# --- CMP-1: events the baseline was not assessed for ---------------------------------------

DOUBLED: list[SegmentSpec] = [(c, 1, chromosome_length(B, c), 4.0, 2.0, 2.0) for c in AUTOSOMES]


def with_8q(fraction: float) -> list[SegmentSpec]:
    """A doubled genome with 3+2 copies over the first `fraction` of 8q."""
    q = ARMS["8q"]
    end = q.start + int((q.end - q.start + 1) * fraction)
    return [
        *without("8", DOUBLED),
        ("8", 1, q.start - 1, 4.0, 2.0, 2.0),
        ("8", q.start, end, 5.0, 3.0, 2.0),
        ("8", end + 1, chromosome_length(B, "8"), 4.0, 2.0, 2.0),
    ]


def events_line(ts: TumourSet, base: list[PathEvent], later: list[PathEvent]) -> str:
    """The line for B against the baseline A, with the given timed events in each."""
    a, b = ts.tumours
    ts = TumourSet(
        (
            replace(a, results=a.results.model_copy(update={"evolution": _reading(*base)})),
            replace(b, results=b.results.model_copy(update={"evolution": _reading(*later)})),
        ),
        "A",
        True,
    )
    (line,) = [x for x in build_comparison(ts, PARAMS).evolution if " and not in A (" in x]
    return line.partition("): ")[2]


GAIN = [_event("8q_gain", "gain", "after")]


def test_an_arm_the_baseline_did_not_call_is_not_reported_as_new(tmp_path: Path) -> None:
    # 79% is just under the 80% cutoff: not called. 82% is a gain.
    later = analysed(tmp_path, "later", with_8q(0.82))
    near = two(analysed(tmp_path, "near", with_8q(0.79)), later, "A")
    assert one(pair_of(near), "arm", "8q").verdict == "not_assessed"
    unknown = "none; not assessed or not comparable in A: 8q gain"
    assert events_line(near, [], GAIN) == unknown
    unmeasured = two(analysed(tmp_path, "no8", without("8", DOUBLED)), later, "A")
    assert events_line(unmeasured, [], GAIN) == unknown
    other_rule = analysed(tmp_path, "rule", with_8q(0.9), params={"arm.altered_fraction": 0.95})
    assert events_line(two(other_rule, later, "A"), [], GAIN) == unknown


def test_the_same_through_a_whole_analysis_with_gains_counted(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Nothing counts while gain timing is not validated, which hides the fault; count it."""
    monkeypatch.setattr("onca.evolution.reading.feature_validated", lambda _feature: True)
    later = analysed(tmp_path, "later", with_8q(0.82))
    for name, base, expected in (
        ("near", with_8q(0.79), "none; not assessed or not comparable in A: 8q gain"),
        ("flat", DOUBLED, "8q gain"),
    ):
        ts = two(analysed(tmp_path, name, base), later, "A")
        reading = ts.tumours[1].results.evolution
        assert reading is not None and [e.event_id for e in reading.events if e.counts] == [
            "8q_gain"
        ]
        lines = build_comparison(ts, PARAMS).evolution
        which = "only kinds of event that a passed independent check covers"
        assert f"In B and not in A ({which}): {expected}" in lines


def test_an_arm_the_baseline_called_the_same_or_neutral(tmp_path: Path) -> None:
    later = analysed(tmp_path, "later", with_8q(0.82))
    # The baseline's own list lacks the event, but its arm call is the same gain.
    same = two(analysed(tmp_path, "same", with_8q(0.9)), later, "A")
    assert events_line(same, [], GAIN) == "none"
    flat = two(analysed(tmp_path, "flat", DOUBLED), later, "A")
    assert events_line(flat, [], GAIN) == "8q gain"


@pytest.mark.parametrize(
    ("chr9", "expected"),
    [
        ((4.0, 2.0, 2.0), "9p LOH"),  # measured, no LOH
        ((4.0, 4.0, 0.0), "none"),  # LOH there too
        ((4.0, None, None), "none; not assessed or not comparable in A: 9p LOH"),  # no alleles
    ],
)
def test_loh_the_baseline_was_not_measured_for(
    tmp_path: Path, chr9: tuple[float, float | None, float | None], expected: str
) -> None:
    n = chromosome_length(B, "9")
    base = analysed(tmp_path, "base", [*without("9", DOUBLED), ("9", 1, n, *chr9)])
    later = analysed(tmp_path, "later", [*without("9", DOUBLED), ("9", 1, n, 4.0, 4.0, 0.0)])
    assert events_line(two(base, later, "A"), [], [_event("9p_loh", "loh", "before")]) == expected


# --- CMP-2: regions the other tumour did not measure ---------------------------------------


def chr11_missing(start: int, end: int) -> list[SegmentSpec]:
    return [
        *without("11"),
        ("11", 1, start - 1, 2.0, 1.0, 1.0),
        ("11", end + 1, N11, 2.0, 1.0, 1.0),
    ]


def test_a_region_with_no_data_in_the_other_tumour_is_not_assessed(tmp_path: Path) -> None:
    full = analysed(tmp_path, "full")
    bare = analysed(tmp_path, "bare", chr11_missing(60_000_001, 80_000_000))
    ts = two(full, bare)
    c = one(pair_of(ts), "region", "amplification")
    assert (c.verdict, c.only_in, c.reason) == ("not_assessed", None, "B: not covered")
    swapped = one(pair_of(two(bare, full)), "region", "amplification")
    assert (swapped.verdict, swapped.reason) == ("not_assessed", "A: not covered")
    text = summary_text(build_comparison(ts, PARAMS))
    region = next(x for x in text.splitlines() if x.startswith("  Amplification region"))
    assert "not assessed" in region and "only in" not in region and "B: not assessed here" in region


def test_a_partly_measured_region_states_the_share(tmp_path: Path) -> None:
    full = analysed(tmp_path, "full")
    # The region is 1,500,000 bp. Without its last 600,000 bp, 60% was measured; without its
    # last 900,000 bp, 40%, under the 50% any matching region would have needed.
    most = analysed(tmp_path, "most", chr11_missing(AMP[2] - 599_999, AMP[2]))
    c = one(pair_of(two(full, most)), "region", "amplification")
    assert (c.verdict, c.only_in, c.confidence) == ("only_in", "A", "borderline")
    assert "only 60% of this region was measured there" in c.reason
    less = analysed(tmp_path, "less", chr11_missing(AMP[2] - 899_999, AMP[2]))
    c = one(pair_of(two(full, less)), "region", "amplification")
    assert (c.verdict, c.reason) == ("not_assessed", "B: only 40% of this region was measured")


def test_a_measured_tumour_without_the_region_says_so(tmp_path: Path) -> None:
    flat = analysed(tmp_path, "flat", [*without("11"), ("11", 1, N11, 2.0, 1.0, 1.0)])
    ts = two(analysed(tmp_path, "full"), flat)
    text = summary_text(build_comparison(ts, PARAMS))
    region = next(x for x in text.splitlines() if x.startswith("  Amplification region"))
    assert "only in A" in region and "B: no matching region" in region


# --- CMP-4: a neighbour touching a matched region ------------------------------------------


def test_a_matched_region_keeps_its_verdict_beside_a_neighbour(tmp_path: Path) -> None:
    pieces = [(69_000_001, 70_400_000), (70_480_001, 85_000_000)]
    specs: list[SegmentSpec] = without("11")
    cursor = 1
    for start, end in pieces:
        specs += [("11", cursor, start - 1, 2.0, 1.0, 1.0), ("11", start, end, 10.0, 8.0, 2.0)]
        cursor = end + 1
    specs.append(("11", cursor, N11, 2.0, 1.0, 1.0))
    ts = two(analysed(tmp_path, "full"), analysed(tmp_path, "pieces", specs))
    pair = pair_of(ts)
    found = [c for c in pair.comparisons if c.kind == "region" and c.key.startswith("ampl")]
    assert [c.verdict for c in found] == ["shared", "partly_overlapping"]
    # Every region still has exactly one verdict.
    assert [len(c.a.finding_ids) for c in found] == [1, 0]
    assert [len(c.b.finding_ids) for c in found] == [1, 1]
    assert "match another region" in found[1].reason
    assert "matches another region" in summary_text(build_comparison(ts, PARAMS))


# --- CMP-5: one copy number, two amplification cutoffs --------------------------------------


def test_differing_amplification_cutoffs_are_explained(tmp_path: Path) -> None:
    flat = [(c, 1, chromosome_length(B, c), 2.0, 1.0, 1.0) for c in AUTOSOMES if c != "11"]
    four: list[SegmentSpec] = [
        *flat,
        ("11", 1, AMP[1] - 1, 2.0, 1.0, 1.0),
        ("11", AMP[1], AMP[2], 4.0, 2.0, 2.0),
        ("11", AMP[2] + 1, N11, 2.0, 1.0, 1.0),
    ]
    a = analysed(tmp_path, "low", four, ploidy=1.7)
    b = analysed(tmp_path, "high", four, ploidy=2.4)
    pair = pair_of(two(a, b))
    gene = one(pair, "gene", "CCND1")
    # Calls and verdict stay as they were: 4 copies is over 2 x 1.7 and under 2 x 2.4.
    assert (gene.a.call, gene.b.call, gene.verdict) == ("amplification", "gain", "different")
    note = "amplification needs 3.40 copies in A and 4.80 in B"
    assert note in gene.reason and note in one(pair, "region").reason
    assert any("from 3.40 copies in A and 4.80 in B" in x for x in pair.caveats)
    same = pair_of(two(a, analysed(tmp_path, "low2", four, ploidy=1.7)))
    assert not any("3.40" in x for x in same.caveats)


# --- CMP-6: validation status ----------------------------------------------------------------


def test_every_surface_says_a_call_is_not_validated(tmp_path: Path) -> None:
    n = chromosome_length(B, "17")
    lost = analysed(tmp_path, "lost", [*without("17"), ("17", 1, n, 1.0, 1.0, 0.0)])
    ts = two(analysed(tmp_path, "full"), lost)
    cf = build_comparison(ts, PARAMS)
    pair = cf.pairs[0]
    # Independent evidence agrees with amplification and arm calls only.
    assert status_words(one(pair, "gene", "TP53")) == label_words("gene_cn.gain_loss")
    assert status_words(one(pair, "gene", "CCND1")) == label_words("gene_cn.amplification")
    assert status_words(one(pair, "arm", "17p")) == label_words("aneuploidy")
    lines = summary_text(cf).splitlines()
    cdkn2a = next(x for x in lines if x.startswith("  CDKN2A"))
    assert "[clear; independent evidence: disagrees (GISTIC)]" in cdkn2a
    assert "evidence" not in next(x for x in lines if x.startswith("  Arm 17p"))
    genes = next(x for x in lines if x.startswith("Genes:"))
    assert "only in B (clear; independent evidence: " in genes
    tables = comparison_tables(cf, ts)
    (tp53,) = [r for r in tables["genes"] if r["gene"] == "TP53"]
    assert {tp53["a_validation"], tp53["b_validation"]} == {label_words("gene_cn.gain_loss")}
    assert all("disagrees (ABSOLUTE)" in r["a_validation"] for r in tables["regions"])
    # Ploidy disagrees with ABSOLUTE, so its line says so.
    assert "disagrees (ABSOLUTE)" in next(x for x in lines if x.startswith("  Ploidy"))
    assert PREDATES_LABELS not in summary_text(cf)


def test_a_status_missing_from_an_older_file_is_said(tmp_path: Path) -> None:
    pair = pair_of(two(analysed(tmp_path, "a"), analysed(tmp_path, "b")))
    c = one(pair, "gene", "CDKN2A")
    old = c.model_copy(
        update={s: getattr(c, s).model_copy(update={"validation": ""}) for s in ("a", "b")}
    )
    assert status_words(old) == "label not recorded"


# --- CMP-7: copy-neutral LOH -----------------------------------------------------------------


def test_copy_neutral_loh_in_one_tumour_is_not_called_no_events(tmp_path: Path) -> None:
    n = chromosome_length(B, "17")
    loh = analysed(tmp_path, "loh", [*without("17"), ("17", 1, n, 2.0, 2.0, 0.0)])
    cf = build_comparison(two(analysed(tmp_path, "full"), loh), PARAMS)
    text = summary_text(cf)
    assert "no events in either tumour" not in text
    assert "Arms: no gain or loss in either tumour; copy-neutral LOH is not compared by arm" in text
    assert LOH_CAVEAT in cf.pairs[0].caveats


# --- CMP-8 and CMP-9: measured values ----------------------------------------------------------


def test_values_measured_over_different_parts_say_so(tmp_path: Path) -> None:
    busy: list[SegmentSpec] = [
        (c, 1, chromosome_length(B, c), 3.0, 2.0, 1.0)
        if int(c) % 2
        else (c, 1, chromosome_length(B, c), 2.0, 1.0, 1.0)
        for c in AUTOSOMES
    ]
    part = [s for s in busy if int(s[0]) <= 6]
    a = analysed(tmp_path, "whole", busy, ploidy=2.0)
    pair = pair_of(two(a, analysed(tmp_path, "part", part, ploidy=2.0)))
    # 39 arms in all; chromosomes 1 to 6 have two each.
    assert value(pair, "aneuploidy_score").note == (
        "the score counts called arms only: 39 in A, 12 in B"
    )
    share = sum(chromosome_length(B, str(c)) for c in range(1, 7)) / sum(
        chromosome_length(B, c) for c in AUTOSOMES
    )
    shown = f"{100 * share:.0f}%"
    cover = f"cover 100% of the autosomes in A and {shown} in B"
    assert value(pair, "fga").note == f"segments {cover}"
    assert value(pair, "loh_fraction").note == f"segments with known alleles {cover}"
    assert any(f"{shown} of the autosomes in B" in c for c in pair.caveats)
    assert value(pair, "fga").difference is not None  # still shown, as the values are


def test_a_supplied_ploidy_against_a_calculated_one_says_so(tmp_path: Path) -> None:
    a, b = analysed(tmp_path, "given", ploidy=2.4), analysed(tmp_path, "worked")
    pair = pair_of(two(a, b))
    note = "A: ploidy supplied with the input; B: calculated from the segments"
    assert value(pair, "ploidy").note == note
    assert value(pair_of(two(b, analysed(tmp_path, "worked2"))), "ploidy").note == ""


@pytest.mark.parametrize(
    ("key", "a", "b", "shown"),
    [
        ("loh_fraction", 0.0, 0.02896, "+3%"),
        ("fga", 0.30, 0.10, "-20%"),
        ("fga", 0.001, 0.003, "less than 1%"),
        ("fga", 0.3, 0.3, "0%"),
        ("ploidy", 2.6, 2.004, "-0.60"),
        ("aneuploidy_score", 19.0, 6.0, "-13"),
        ("cin:CX3", 0.1, 0.25, "+0.15"),
    ],
)
def test_differences_are_shown_like_their_values(key: str, a: float, b: float, shown: str) -> None:
    v = ValuePair(key=key, title=key, a=a, b=b, a_display="", b_display="", difference=b - a)
    assert difference_text(v) == shown


# --- CMP-11: one tumour under two labels --------------------------------------------------------


def test_one_input_under_two_labels_is_said_first(tmp_path: Path) -> None:
    path = analysed(tmp_path, "x", input_name="one")
    again = analysed(tmp_path, "y", input_name="one", params={"arm.altered_fraction": 0.7})
    same_file = pair_of(two(path, path)).caveats[0]
    assert "the same results file" in same_file and SAME_INPUT in same_file
    same_input = pair_of(two(path, again)).caveats[0]
    assert "analysed from the same input file" in same_input and SAME_INPUT in same_input
    other = pair_of(two(path, analysed(tmp_path, "z")))
    assert not any(SAME_INPUT in c for c in other.caveats)


# --- TST-03: gene panel versions ----------------------------------------------------------------


def test_different_gene_panels_are_not_comparable(tmp_path: Path) -> None:
    ts = two(analysed(tmp_path, "a"), analysed(tmp_path, "b"))
    a, b = ts.tumours
    results = dict(b.results.tool_results)
    data = {**results["gene_cn"].data, "panel_version": "v9"}
    results["gene_cn"] = results["gene_cn"].model_copy(update={"data": data})
    b = replace(b, results=b.results.model_copy(update={"tool_results": results}))
    pair = compare_pair(a, b, 0.5)
    gene = one(pair, "gene", "CDKN2A")
    assert gene.verdict == "not_comparable"
    assert gene.reason == "made with different versions of the Onca gene panel (v1.1 and v9)"
    # Regions do not depend on the gene list.
    assert {c.verdict for c in pair.comparisons if c.kind == "region"} == {"shared"}


def test_two_samples_of_one_file_are_not_called_the_same_input(tmp_path: Path) -> None:
    """The input hash covers a whole file, which can hold several samples."""
    first = analysed(tmp_path, "p1", input_name="cohort")
    second = analysed(tmp_path, "p2", without("11"), input_name="cohort")
    assert not any(SAME_INPUT in c for c in pair_of(two(first, second)).caveats)
