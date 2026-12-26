"""Tests for the registered two-hit checks H1-H5. Made-up data only."""

from __future__ import annotations

import gzip
import json
import math
import random
import subprocess
from itertools import pairwise
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from onca.annotation import TAYLOR_ARMS
from onca.genome import AUTOSOMES, chromosome_length
from onca.ingest import annotated
from onca.two_hit import rules
from scripts.validation import two_hit_checks as m

NO_HIT, ONE_HIT = m.ANSWERS.index("no_hit"), m.ANSWERS.index("one_hit")
TP53 = m.INDEX["TP53"]

# --- statistics -----------------------------------------------------------------------------

# UCB admissions 1973 by department (Bickel, Hammel and O'Connell, Science 1975; the UCBAdmissions
# table of R's datasets): men admitted and rejected, women admitted and rejected.
UCB = [
    (512, 313, 89, 19),
    (353, 207, 17, 8),
    (120, 205, 202, 391),
    (138, 279, 131, 244),
    (53, 138, 94, 299),
    (22, 351, 24, 317),
]


def test_mantel_haenszel_gives_the_published_ucb_result():
    # R's mantelhaen.test(UCBAdmissions), as printed in many texts: common odds ratio 0.9046968,
    # 95% limits (Robins-Breslow-Greenland) 0.7719074 and 1.0603298. Without continuity correction
    # its chi-squared is 1.5246, two-sided p 0.2169; the ratio is below 1, so one-sided 1 - p/2.
    odds, low, high, p = m.mantel_haenszel(UCB)
    assert odds == pytest.approx(0.9046968, abs=1e-7)
    assert low == pytest.approx(0.7719074, abs=1e-6)
    assert high == pytest.approx(1.0603298, abs=1e-6)
    assert p == pytest.approx(1 - 0.2169 / 2, abs=1e-4)


def test_one_table_by_hand():
    # a, b, c, d = 10, 5, 4, 11 (n = 30). Odds ratio 110 / 20 = 5.5. For one table the variance of
    # the log is Woolf's 1/10 + 1/5 + 1/4 + 1/11. Expected a = 15 x 14 / 30 = 7; variance
    # 15 x 15 x 14 x 16 / (900 x 29) = 1.931034; z = 3 / 1.389617 = 2.158868; p = 0.01543.
    odds, low, high, p = m.mantel_haenszel([(10, 5, 4, 11)])
    half = 1.959964 * math.sqrt(1 / 10 + 1 / 5 + 1 / 4 + 1 / 11)
    assert odds == pytest.approx(5.5)
    assert low == pytest.approx(5.5 * math.exp(-half), rel=1e-6)
    assert high == pytest.approx(5.5 * math.exp(half), rel=1e-6)
    assert p == pytest.approx(0.01543, abs=2e-5)


def test_tables_with_an_empty_row_or_column_add_nothing():
    empty = [(0, 0, 40, 60), (7, 9, 0, 0), (5, 0, 90, 0), (0, 5, 0, 90), (1, 0, 0, 0)]
    assert m.mantel_haenszel([*UCB, *empty]) == m.mantel_haenszel(UCB)
    assert all(math.isnan(x) for x in m.mantel_haenszel(empty))
    assert all(math.isnan(x) for x in m.mantel_haenszel([]))


def test_an_infinite_or_zero_ratio_has_no_invented_limits():
    odds, low, high, p = m.mantel_haenszel([(5, 0, 5, 10)])
    assert odds == math.inf and math.isnan(low) and math.isnan(high) and p < 0.05
    odds, low, high, p = m.mantel_haenszel([(0, 5, 10, 5)])
    assert odds == 0 and math.isnan(low) and math.isnan(high) and p > 0.95


def test_kappa_by_hand():
    # Both no 15, first no and second yes 10, first yes and second no 5, both yes 20: agreement
    # 35/50 = 0.7; by chance 0.5 x 0.6 + 0.5 x 0.4 = 0.5; kappa 0.2 / 0.5 = 0.4.
    assert m.kappa(15, 10, 5, 20) == pytest.approx(0.4)
    assert math.isnan(m.kappa(0, 0, 0, 30)) and math.isnan(m.kappa(0, 0, 0, 0))


def test_thirds_with_ties_and_uneven_groups():
    # Group A by value then barcode: a5(1) a1(2) a2(2) a3(2) a4(3); floor(3 x rank0 / 5) =
    # 0 0 1 1 2. Group B has two tumours: 0 and floor(3/2) = 1.
    names = ["a3", "a1", "a2", "a4", "a5", "b2", "b1"]
    groups = np.array(["A"] * 5 + ["B"] * 2)
    values = np.array([2, 2, 2, 3, 1, 9, 9])
    assert m.thirds(groups, values, names).tolist() == [1, 0, 1, 2, 0, 1, 0]


def test_resampling_is_repeatable_and_draws_whole_tumours():
    totals: list[int] = []

    def mean(drawn: np.ndarray) -> float:
        totals.append(int(drawn.sum()))
        return float(drawn @ np.arange(50)) / 50

    first = m.resampled_limits(50, mean)
    assert first == m.resampled_limits(50, mean)
    assert set(totals) == {50} and len(totals) == 2 * m.RESAMPLES
    assert first[0] < 24.5 < first[1] and first[2] == 0
    assert m.resampled_limits(5, lambda d: math.nan)[2] == m.RESAMPLES
    assert m.resampled_limits(5, lambda d: math.inf if d[0] else 1.0)[1] == math.inf


# --- the checks on made-up answers ----------------------------------------------------------


def blank(types: list[str]) -> m.Cohort:
    """Nothing found anywhere: no LOH, no mutation, both programs equal, no ASCAT."""
    t, g = len(types), len(m.GENES)

    def calls() -> m.Calls:
        answer = np.full((t, g), NO_HIT)
        answer[:, ~m.AUTOSOMAL] = m.CANT_TELL
        no = np.zeros((t, g), dtype=bool)
        return m.Calls(
            answer, np.full((t, g), m.NOT_LOST), no.copy(), no.copy(), np.full((t, g), -np.inf)
        )

    main = calls()
    no = np.zeros((t, g), dtype=bool)
    return m.Cohort(
        barcodes=[f"S{i:05d}" for i in range(t)],
        cancer_type=np.array(types),
        purity=np.linspace(0.2, 0.9, t),
        n_pass=np.full(t, 50),
        main=main,
        main_no_clinvar=main,
        ascat=calls(),
        ascat_no_clinvar=calls(),
        in_ascat=np.zeros(t, dtype=bool),
        recount=main.answer.copy(),
        event=no.copy(),
        silent=no.copy(),
        filtered=no.copy(),
        unreadable=no.copy(),
        tp53_other=np.zeros(t, dtype=bool),
        loh_bp=np.zeros((t, 22)),
        known_bp=np.full((t, 22), 100.0),
    )


def answer_from(calls: m.Calls) -> None:
    """Fill the answers that follow from LOH and at most one counted mutation."""
    lost = calls.state == m.LOST
    calls.share_high[lost & calls.counted] = 1.0
    calls.answer[:] = NO_HIT
    calls.answer[lost | calls.counted] = ONE_HIT
    calls.answer[lost & calls.counted] = m.LIKELY
    calls.answer[:, ~m.AUTOSOMAL] = m.CANT_TELL


def simulated(loh_mutated: float, loh_other: float, *, silent_link: bool = False) -> m.Cohort:
    rng = np.random.default_rng(7)
    c = blank(["AAA", "BBB", "CCC"] * 400)
    shape = c.main.state.shape
    c.purity = rng.uniform(0.2, 1, shape[0])
    c.n_pass = rng.integers(10, 600, shape[0])
    for gene in m.H4_GENES:
        c.main.breaking[:, m.INDEX[gene]] = rng.random(shape[0]) < 0.25
    c.main.counted[:] = c.main.breaking
    c.event[:] = c.main.counted
    c.tp53_other = c.main.breaking[:, TP53].copy()
    lost = rng.random(shape) < np.where(c.main.breaking, loh_mutated, loh_other)
    c.main.state[:] = np.where(lost, m.LOST, m.NOT_LOST)
    answer_from(c.main)
    c.recount = c.main.answer.copy()
    chance = np.where(lost, 0.04, 0.01) if silent_link else 0.015
    c.silent = rng.random(shape) < chance
    c.in_ascat[:] = True
    flipped = lost ^ (rng.random(shape) < 0.03)
    c.ascat.state[:] = np.where(flipped, m.LOST, m.NOT_LOST)
    c.ascat.counted[:], c.ascat.breaking[:] = c.main.counted, c.main.breaking
    answer_from(c.ascat)
    c.ascat_no_clinvar = c.ascat
    c.loh_bp = rng.uniform(0, 100, c.loh_bp.shape)
    return c


def statuses(c: m.Cohort) -> dict[str, str]:
    return {k: r["status"] for k, r in m.run_checks(c)["checks"].items()}


def test_a_cohort_with_a_true_signal_passes_everything():
    c = simulated(0.92, 0.25)
    result = m.run_checks(c)
    assert {k: r["status"] for k, r in result["checks"].items()} == dict.fromkeys(
        ("H1", "H2", "H3", "H4", "H5"), m.PASS
    )
    assert result["all_pass"] is True
    assert result["checks"]["H4"]["genes_passing"] == 8
    assert result == m.run_checks(c)  # the same limits again


def test_loh_everywhere_fails_h2_and_passes_neither_h4_nor_h5():
    got = statuses(simulated(1.0, 1.0))
    assert got["H2"] == m.FAIL
    assert got["H4"] == got["H5"] == m.NO_DATA


def test_much_loh_without_a_link_to_mutations_fails_h2_and_h4():
    got = statuses(simulated(0.9, 0.9))
    assert got["H2"] == m.FAIL and got["H4"] == m.FAIL


def test_a_link_between_silent_mutations_and_loh_fails_h5():
    c = simulated(0.92, 0.25, silent_link=True)
    r = m.check_h5(c, c.main)
    assert r["status"] == m.FAIL and r["odds_ratio"] > 2


def test_h1_finds_a_planted_disagreement():
    c = blank(["AAA"] * 20)  # 3,920 pairs: 3 differences are under 0.1%, 4 are over
    c.event[0, TP53] = True
    assert m.check_h1(c)["status"] == m.PASS
    c.recount[0, TP53] = m.LIKELY
    r = m.check_h1(c)
    assert r["status"] == m.TO_EXPLAIN and r["different"] == 1
    assert r["equal_share_with_a_mutation"] == 0
    assert r["differences"] == [
        {
            "gene": "TP53",
            "onca": "no_hit",
            "copy_state": "no_copy_lost",
            "recount": "likely",
            "tumours": 1,
        }
    ]
    c.recount[1:4, TP53] = m.LIKELY
    assert m.check_h1(c)["status"] == m.FAIL


def test_h1_stays_open_when_onca_refused_a_tumour():
    c = blank(["AAA"] * 198)  # 2 refused of 200 is 1%, which is not above the limit
    c.left_out = {"refused": {"MC3 rows refused": 2}}
    r = m.check_h1(c)
    assert r["different"] == 0 and r["status"] == m.TO_EXPLAIN
    assert r["refused"] == {"MC3 rows refused": 2}
    assert "2 tumours refused (MC3 rows refused: 2)" in m._h1_text(r)
    c.recount[0:40, TP53] = m.LIKELY
    assert m.check_h1(c)["status"] == m.FAIL


def test_h1_lacks_data_when_over_one_in_a_hundred_tumours_are_refused():
    c = blank(["AAA"] * 198)
    c.left_out = {"refused": {"MC3 rows refused": 2, "ABSOLUTE segments refused": 1}}
    assert m.check_h1(c)["status"] == m.NO_DATA
    c.recount[0:40, TP53] = m.LIKELY  # a failed mark is still a failure
    assert m.check_h1(c)["status"] == m.FAIL


def weighted_cohort() -> m.Cohort:
    """Purity rises along each type, so its nine tumours are thirds of three.

    A, third 0: two mutated (one likely), one comparison with LOH.
    A, third 1: one mutated (likely), two comparisons, one with LOH.
    A, third 2: three comparisons with LOH, no mutated tumour.
    B, third 0: three mutated, all likely, no comparison. B, thirds 1 and 2: comparisons only.
    """
    c = blank(["A"] * 9 + ["B"] * 9)
    mutated, lost = [0, 1, 3, 9, 10, 11], [0, 2, 3, 4, 6, 7, 8, 9, 10, 11]
    c.main.breaking[mutated, TP53] = c.main.counted[mutated, TP53] = True
    c.tp53_other[mutated] = True
    c.main.state[lost, TP53] = m.LOST
    answer_from(c.main)
    return c


def test_h2_weights_the_comparison_group_to_the_mutated_tumours():
    c = weighted_cohort()
    r = m.check_h2(c, c.main)
    assert (r["mutated_tumours"], r["likely"]) == (6, 5)
    assert r["likely_share"] == pytest.approx(5 / 6)
    assert r["likely_share_where_compared"] == pytest.approx(2 / 3)
    assert r["comparison_loh_share"] == pytest.approx((2 * 1 + 1 * 0.5) / 3)
    assert r["difference"] == pytest.approx(2 / 3 - 2.5 / 3)
    assert r["mutated_without_comparison"] == 3
    assert r["mutated_without_comparison_share"] == pytest.approx(0.5)
    assert r["status"] == m.FAIL  # exactly half without a comparison is still enough


def test_h2_fails_on_the_share_alone():
    c = blank(["A"] * 60)  # purity thirds of 20: ten mutated, six likely; one of ten others in LOH
    place = np.arange(60) % 20
    mutated = place < 10
    c.main.breaking[mutated, TP53] = c.main.counted[mutated, TP53] = True
    c.tp53_other = mutated
    c.main.state[(place < 6) | (place == 10), TP53] = m.LOST
    answer_from(c.main)
    r = m.check_h2(c, c.main)
    assert r["likely_share"] == pytest.approx(0.6)
    assert r["comparison_loh_share"] == pytest.approx(0.1)
    assert r["difference"] == pytest.approx(0.5) and r["status"] == m.FAIL


def test_h2_has_not_enough_data_when_more_than_half_have_no_comparison():
    c = weighted_cohort()
    c.tp53_other[2] = True  # the only comparison tumour of A, third 0
    r = m.check_h2(c, c.main)
    assert r["mutated_without_comparison"] == 5 and r["status"] == m.NO_DATA
    c = blank(["A"] * 9)
    assert m.check_h2(c, c.main)["status"] == m.NO_DATA


def test_h2_deleted_genes_and_left_out_comparisons():
    c = weighted_cohort()
    # Onca calls a partly deleted gene "likely"; here it is not, but it stays in the denominator.
    c.main.state[0, TP53], c.main.answer[0, TP53] = m.PARTLY, m.LIKELY
    c.main.state[1, TP53], c.main.answer[1, TP53] = m.DELETED, 0
    c.main.state[3, TP53] = m.UNKNOWN
    c.main.state[4, TP53], c.main.state[5, TP53] = m.DELETED, m.PARTLY
    c.main.state[6, TP53] = m.UNKNOWN
    c.filtered[7, TP53] = True
    c.unreadable[8, TP53] = True
    r = m.check_h2(c, c.main)
    assert (r["mutated_tumours"], r["likely"]) == (5, 3)
    assert r["left_out_mutated"]["copy-number state unknown"] == 1
    assert {k: v for k, v in r["left_out_comparison"].items() if v} == {
        "another PASS TP53 mutation": 1,
        "a filtered TP53 mutation that would have counted": 1,
        "copy-number state unknown": 1,
        "deleted": 1,
        "partly deleted": 1,
    }
    assert "copy number unknown in 1 mutated and 1 comparison tumours" in m._h2_text(r)


def test_heavily_mutated_and_untyped_tumours_are_not_in_h2_h4_h5():
    c = simulated(0.92, 0.25)
    c.n_pass[:300] = 1000
    c.n_pass[300:600] = 1001
    c.cancer_type[600:900] = ""
    assert c.eligible.sum() == 600
    counted = m.check_h2(c, c.main)["mutated_tumours"]
    assert counted == c.main.breaking[c.eligible, TP53].sum()
    h3 = m.check_h3(c, c.main, c.ascat)
    assert h3["all_tumours"]["pairs"] == c.main.counted.sum()
    assert h3["without_heavily_mutated"]["pairs"] == c.main.counted[c.n_pass <= 1000].sum()


def test_exactly_on_a_mark():
    assert m._at_least(0.7 - 0.4, 0.30) and not m._at_least(0.2999, 0.30)


def repeat_cohort(tables: int) -> m.Cohort:
    """Each tumour has one counted TP53 mutation; ``tables`` copies of 15, 10, 5 and 20 pairs."""
    cells = ([0] * 15 + [1] * 10 + [2] * 5 + [3] * 20) * tables
    c = blank(["A"] * len(cells))
    c.in_ascat[:] = True
    code = np.array(cells)
    for calls, yes in ((c.main, code >= 2), (c.ascat, code % 2 == 1)):
        calls.counted[:, TP53] = True
        calls.state[yes, TP53] = m.LOST
        answer_from(calls)
    return c


def test_h3_kappa_and_the_minimum_number_of_pairs():
    c = repeat_cohort(10)
    r = m.check_h3(c, c.main, c.ascat)
    assert r["status"] == m.FAIL
    assert r["all_tumours"] == r["without_heavily_mutated"]
    r = r["all_tumours"]
    assert r["kappa"] == pytest.approx(0.4) and r["pairs"] == 500
    assert r["table"] == {
        "neither_likely": 150,
        "ascat_only": 100,
        "absolute_only": 50,
        "both_likely": 200,
    }
    assert r["kappa_low"] < 0.4 < r["kappa_high"]
    c.ascat = c.main
    assert m.check_h3(c, c.main, c.ascat)["status"] == m.PASS
    c.in_ascat[0] = False
    assert m.check_h3(c, c.main, c.ascat)["status"] == m.NO_DATA  # 499 pairs


@pytest.mark.parametrize(
    ("light", "heavy", "wanted"),  # tumours: (agreeing, disagreeing) up to and above 1,000
    [
        ((600, 0), (600, 0), "pass"),
        ((600, 0), (0, 600), "fail"),  # fails only with the heavily mutated
        ((0, 600), (4800, 0), "fail"),  # fails only without them
        ((500, 0), (0, 0), "pass"),
        ((499, 0), (600, 0), "not enough data"),
    ],
)
def test_h3_must_pass_with_and_without_heavily_mutated_tumours(light, heavy, wanted):
    cells = zip(([0, 3], [1, 2]) * 2, light + heavy, strict=True)
    code = np.concatenate([np.resize(kind, n) for kind, n in cells])
    c = blank(["A"] * len(code))
    c.in_ascat[:] = True
    c.n_pass = np.where(np.arange(len(code)) < sum(light), 1000, 1001)
    for calls, yes in ((c.main, code >= 2), (c.ascat, code % 2 == 1)):
        calls.counted[:, TP53] = True
        calls.state[yes, TP53] = m.LOST
        answer_from(calls)
    r = m.check_h3(c, c.main, c.ascat)
    assert r["status"] == wanted
    assert r["all_tumours"]["pairs"] == len(code)
    assert r["without_heavily_mutated"]["pairs"] == sum(light)
    assert f"{sum(light)} pairs" in m._h3_text(r)


def test_ascat_uses_the_first_passing_primary_case_of_a_patient(tmp_path):
    rows = [
        ("met", "TCGA-ZZ-0001-06A", 0.5, "Pass"),
        ("late", "TCGA-ZZ-0001-01B", 0.6, "Pass"),
        ("first", "TCGA-ZZ-0001-01A", 0.7, "Pass"),
        ("failed", "TCGA-ZZ-0002-01A", 0.7, "Wrong fit"),
        ("second", "TCGA-ZZ-0002-01B", 0.8, "Pass"),
        ("only", "TCGA-ZZ-0003-06A", 0.8, "Pass"),
    ]
    summary = pd.DataFrame(rows, columns=["name", "barcodeTumour", "purity", "QC"])
    cases, more = m.choose_ascat(summary, tmp_path)
    assert cases == {
        "TCGA-ZZ-0001": (tmp_path / "first.segments.txt", 0.7),
        "TCGA-ZZ-0002": (tmp_path / "second.segments.txt", 0.8),
    }
    assert more == {"TCGA-ZZ-0001": 1, "TCGA-ZZ-0002": 0}


def test_h3_leaves_out_cant_tell_and_partly_deleted_pairs():
    c = repeat_cohort(1)
    c.main.answer[0, TP53] = m.CANT_TELL
    c.ascat.state[1, TP53] = m.PARTLY
    c.ascat.state[49, TP53], c.ascat.answer[49, TP53] = m.DELETED, 0  # now "not likely"
    x = m.INDEX["KDM6A"]
    c.main.counted[:, x] = c.ascat.counted[:, x] = True
    r = m.check_h3(c, c.main, c.ascat)["all_tumours"]
    assert r["left_out"] == {"can't tell in either": 1, "partly deleted in either": 1}
    assert r["pairs"] == 48 and r["table"]["absolute_only"] == 6


def test_h4_needs_six_of_the_eight_whatever_can_be_tested():
    c = simulated(0.92, 0.25)
    for gene, wanted in (("VHL", m.PASS), ("NF1", m.PASS), ("BAP1", m.FAIL)):
        c.main.state[:, m.INDEX[gene]] = m.NOT_LOST  # no stratum adds information
        r = m.check_h4(c, c.main)
        assert not r["genes"][gene]["passes"] and r["genes"][gene]["strata_used"] == 0
        assert r["status"] == wanted
    assert len(r["genes"]) == 8


def test_h4_left_out_tumours():
    c = blank(["A"] * 9)
    c.main.state[0, TP53], c.main.state[1, TP53], c.main.state[2, TP53] = 0, 1, 4
    c.main.counted[3, TP53] = True  # by its ClinVar label only
    c.cancer_type[4] = ""
    r = m.check_h4(c, c.main)["genes"]["TP53"]
    assert {k: v for k, v in r["left_out"].items() if v} == {
        "copy-number state unknown": 1,
        "deleted": 1,
        "partly deleted": 1,
        "only a ClinVar label counts the mutation": 1,
    }
    assert r["none_counted_no_loh"] == 4


def test_h5_needs_a_thousand_silent_pairs_that_add_information():
    c = simulated(0.92, 0.25)
    full = m.check_h5(c, c.main)
    assert full["status"] == m.PASS and full["silent_pairs_used"] >= m.H5_MIN_PAIRS
    assert full["upper_limit_used"] == max(full["high"], full["resampled_high"])
    c.silent[200:] = False
    few = m.check_h5(c, c.main)
    assert few["silent_pairs_used"] < m.H5_MIN_PAIRS and few["status"] == m.NO_DATA


def test_h5_uses_the_wider_limit_when_tumours_give_linked_pairs():
    c = simulated(0.92, 0.25)
    rng = np.random.default_rng(3)
    # Each tumour is lost in all genes or none, and silent mutations cluster in some tumours.
    c.main.state[:] = np.where(rng.random((1200, 1)) < 0.5, m.LOST, m.NOT_LOST)
    c.silent = rng.random(c.silent.shape) < np.where(rng.random((1200, 1)) < 0.1, 0.2, 0.002)
    r = m.check_h5(c, c.main)
    assert r["resampled_high"] > r["high"] and r["upper_limit_used"] == r["resampled_high"]


def test_h5_leaves_out_counted_mutations_deleted_genes_and_chromosome_x():
    c = blank(["A"] * 3)
    c.main.counted[0, TP53] = True
    c.main.state[0, TP53] = m.UNKNOWN  # counted under the first reason only
    c.main.state[1, TP53], c.main.state[2, TP53] = m.DELETED, m.PARTLY
    r = m.check_h5(c, c.main)
    assert r["left_out"] == {
        "counted mutation in the gene": 1,
        "copy-number state unknown": 0,
        "deleted": 1,
        "partly deleted": 1,
    }
    assert r["pairs_used"] + r["pairs_in_uninformative_strata"] == 3 * 185 - 3
    assert r["status"] == m.NO_DATA


def test_loh_thirds_leave_out_the_gene_s_own_chromosome():
    c = blank(["A"] * 3)
    c.loh_bp[:, AUTOSOMES.index("17")] = [90, 50, 10]
    c.loh_bp[:, 0] = [1, 2, 3]
    assert c.loh_third("TP53").tolist() == [0, 1, 2]
    c.known_bp[1] = 0
    assert c.loh_third("TP53").tolist() == [0, -1, 1]


# --- one tumour through both programs -------------------------------------------------------

ALIASES: dict[str, list[str]] = {}
for _old, _gene in annotated.gene_aliases().items():
    ALIASES.setdefault(_gene, []).append(_old)
EFFECTS = [
    *("Nonsense_Mutation", "Frame_Shift_Del", "Splice_Site", "Missense_Mutation"),
    *("Missense_Mutation", "In_Frame_Ins", "Silent", "Intron", "3'UTR", "lincRNA"),
    *("stop_gained", ""),
]
CLINVAR = ["", "", "", "Pathogenic", "pathogenic;uncertain_significance", "benign", "not_provided"]


def mutation(gene: str, effect: str, **over: str) -> dict[str, str]:
    g = m.PANEL[m.INDEX.get(gene, 0)]  # a gene outside the panel gets the first one's place
    middle = str((g.start + g.end) // 2)
    row = {
        "Hugo_Symbol": gene,
        "Chromosome": g.chromosome,
        "Start_Position": middle,
        "End_Position": middle,
        "Reference_Allele": "A",
        "Tumor_Seq_Allele2": "T",
        "Variant_Classification": effect,
        "FILTER": "PASS",
        "t_ref_count": "20",
        "t_alt_count": "80",
        "CLIN_SIG": ".",
        "Tumor_Sample_Barcode": "S",
        "NCBI_Build": "GRCh37",
    }
    return row | over


def random_job(r: random.Random) -> m.Job:
    """A made-up tumour with awkward breaks, gaps, names, places, filters and labels."""
    known = r.choice([1, 1, 0.9, 0.78])
    states = [(1, 1), (0, 1), (2, 0), (2, 1), (1.3, 0.45)]
    if r.random() < 0.5:  # Mb-long deletions fail the input-quality check, which hides "no hit"
        states += [(0, 0), (0.4, 0)]
    segments, rows = [], []
    for chromosome in [*AUTOSOMES, "X"]:
        cuts = {1, chromosome_length(m.BUILD, chromosome) + 1}
        for g in m.PANEL:
            if g.chromosome == chromosome and r.random() < 0.5:
                inside = r.random() < 0.4
                cuts.add(r.randint(g.start, g.end) if inside else g.start - r.randint(1, 9000))
        for start, stop in pairwise(sorted(cuts)):
            end = stop - 1 - r.choice([0] * 9 + [1])
            if end <= start:
                continue
            a, b = r.choice(states)
            alleles = (a, b) if r.random() < known else (math.nan, math.nan)
            segments.append((chromosome, start, end, a + b, *alleles))
    for g in m.PANEL:
        for _ in range(r.choice([0, 1, 1, 2, 3])):
            at = r.randint(g.start, g.end)
            if r.random() < 0.1:
                at = r.choice([g.start - 5000, g.start - 5001, g.end + 5000, g.end + 5001])
            if rows and rows[-1]["Chromosome"] == g.chromosome and r.random() < 0.2:
                at = int(rows[-1]["Start_Position"]) + r.choice([3, 10, 11, 14])
            size = r.choice([1, 1, 4, 12])
            names = [g.gene] * 7 + [r.choice(ALIASES.get(g.gene, [g.gene])), g.gene.lower(), "."]
            depth = r.choice([20, 60, 300])
            alt = r.randint(0, depth)
            rows.append(
                mutation(
                    g.gene,
                    r.choice(EFFECTS),
                    Hugo_Symbol=r.choice(names),
                    Start_Position=str(at),
                    End_Position=r.choice([str(at + size - 1)] * 9 + [""]),
                    Reference_Allele="A" * size,
                    FILTER=r.choice(["PASS"] * 6 + [".", "wga"]),
                    CLIN_SIG=r.choice(CLINVAR),
                    t_ref_count=r.choice([str(depth - alt)] * 9 + [""]),
                    t_alt_count=r.choice([str(alt)] * 9 + ["", "0"]),
                )
            )
    columns = ["chromosome", "start", "end", "total", "hscn1", "hscn2"]
    return m.Job(
        pd.DataFrame(rows), pd.DataFrame(segments, columns=columns), r.choice([0.2, 0.5, 0.8, 1.0])
    )


def judged_cohort(jobs: list[m.Job]) -> m.Cohort:
    judged = [m.judge(j) for j in jobs]
    assert [j.refused for j in judged] == [None] * len(jobs)
    n = len(jobs)
    return m.assemble([f"S{i}" for i in range(n)], ["A"] * n, [0.5] * n, [9] * n, judged, {})


def test_random_tumours_agree_and_a_planted_fault_is_found(monkeypatch):
    jobs = [random_job(random.Random(seed)) for seed in range(12)]
    c = judged_cohort(jobs)
    r = m.check_h1(c)
    assert (r["pairs"], r["different"], r["status"]) == (12 * 196, 0, m.PASS)
    assert np.unique(c.main.answer).size == len(m.ANSWERS)  # every answer occurs
    assert (c.main.likely(rules.MIN_SHARE_HIGH) == c.main.likely()).all()
    assert (c.main.likely(0.65) >= c.main.likely()).all()
    monkeypatch.setattr(rules, "GONE_CN", 0.42)  # copy numbers of 0.45 are no longer "lost"
    assert m.check_h1(judged_cohort(jobs[:4]))["different"] > 0


FLAT = [(c, 1, chromosome_length(m.BUILD, c), 2.0, 1.0, 1.0) for c in [*AUTOSOMES, "X"]]


def tumour(rows: list[dict[str, str]], lost: str = "17", **over: object) -> m.Job:
    segments = [(c, s, e, 1.0, 0.0, 1.0) if c == lost else (c, s, e, *cn) for c, s, e, *cn in FLAT]
    columns = ["chromosome", "start", "end", "total", "hscn1", "hscn2"]
    job = m.Job(pd.DataFrame(rows), pd.DataFrame(segments, columns=columns), 0.8)
    return job._replace(**over)


def test_judge_marks_what_the_checks_need():
    found = m.judge(
        tumour(
            [
                mutation("TP53", "Nonsense_Mutation"),
                mutation("RB1", "Silent"),
                mutation("PTEN", "Silent", Start_Position="1", End_Position="1"),
                mutation("PRKN", "Silent", Hugo_Symbol="PARK2"),
                mutation("APC", "Silent", FILTER="wga"),
                mutation("NF1", "Missense_Mutation", CLIN_SIG="pathogenic"),
                mutation("SMAD4", "Nonsense_Mutation", FILTER="wga"),
            ]
        )
    )
    main, less = found.calls["main"], found.calls["main_no_clinvar"]
    nf1 = m.INDEX["NF1"]
    assert main["answer"][TP53] == main["answer"][nf1] == m.LIKELY
    assert main["breaking"][TP53] and not main["breaking"][nf1] and main["counted"][nf1]
    assert m.ANSWERS[less["answer"][nf1]] == "uncertain" and less["answer"][TP53] == m.LIKELY
    assert not less["counted"][nf1]
    assert {m.GENES[i] for i in np.flatnonzero(found.marks["silent"])} == {"RB1", "PRKN"}
    assert {m.GENES[i] for i in np.flatnonzero(found.marks["filtered"])} == {"SMAD4"}
    assert found.marks["tp53_other"]
    share = found.marks["loh_bp"] / found.marks["known_bp"]
    assert share.tolist() == [float(c == "17") for c in AUTOSOMES]


@pytest.mark.parametrize(
    ("effect", "over", "want"),
    [
        ("Silent", {}, False),
        ("5'Flank", {}, False),
        ("Splice_Region", {}, True),  # the definitions name only silent, intron, UTR and flanking
        ("Missense_Mutation", {}, True),
        ("Missense_Mutation", {"FILTER": "wga"}, False),
        ("Missense_Mutation", {"Start_Position": "1", "End_Position": "1"}, True),
        ("Missense_Mutation", {"Hugo_Symbol": "RB1"}, False),
    ],
)
def test_which_rows_keep_a_tumour_out_of_the_tp53_comparison(effect, over, want):
    maf = pd.DataFrame([mutation("TP53", effect, **over)])
    assert m.silent_and_tp53(maf)[1] is want


def test_a_tumour_onca_refuses_is_left_out_with_its_reason():
    overlapping = tumour([]).segments
    overlapping.loc[1, "chromosome"] = "1"
    rows = [mutation("TP53", "Silent")]
    assert "segments" in m.judge(tumour(rows, segments=overlapping)).refused
    assert "MC3" in m.judge(tumour([mutation("TP53", "Silent", NCBI_Build="GRCh38")])).refused


# --- the approval ---------------------------------------------------------------------------


def git(root: Path, *args: str) -> str:
    who = ["-c", "user.name=t", "-c", "user.email=t@example.org", "-c", "commit.gpgsign=false"]
    done = subprocess.run(
        ["git", "-C", str(root), *who, *args], capture_output=True, text=True, check=True
    )
    return done.stdout.strip()


def commit(root: Path, text: str | None = None) -> str:
    if text is not None:
        file = root / m.DEFINITIONS
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_text(text)
        git(root, "add", ".")
    git(root, "commit", "--allow-empty", "-q", "-m", "x")
    return git(root, "rev-parse", "HEAD")


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    root = tmp_path / "repo"
    root.mkdir()
    git(root, "init", "-q")
    return root


APPROVED = """# Checks

**Definitions approved by Harry on 2026-12-31** (test).

The marks.

## Results

Not run yet.
"""


def test_an_unchanged_approved_file_is_accepted(repo):
    approved = commit(repo, APPROVED)
    commit(repo)
    assert m.approved_commit(approved[:10], repo) == approved
    (repo / m.DEFINITIONS).write_bytes(APPROVED.replace("\n", "\r\n").encode())  # Windows
    assert m.approved_commit(approved, repo) == approved
    commit(repo, APPROVED.replace("Not run yet.", "The first run, pasted here."))
    assert m.approved_commit(approved, repo) == approved


def test_every_other_approval_is_refused(repo):
    before = commit(repo)
    approved = commit(repo, APPROVED)
    with pytest.raises(SystemExit, match="does not contain"):
        m.approved_commit(before, repo)
    for unknown in ("0" * 40, "--all", ""):
        with pytest.raises(SystemExit, match="not a commit"):
            m.approved_commit(unknown, repo)
    git(repo, "checkout", "-q", "-b", "side")
    side = commit(repo)
    git(repo, "checkout", "-q", "-")
    with pytest.raises(SystemExit, match="history"):
        m.approved_commit(side, repo)
    changed = APPROVED.replace("The marks", "Other marks")
    (repo / m.DEFINITIONS).write_text(changed)
    with pytest.raises(SystemExit, match="changed"):
        m.approved_commit(approved, repo)
    commit(repo, changed)
    commit(repo, APPROVED)  # changed and put back
    with pytest.raises(SystemExit, match="changed"):
        m.approved_commit(approved, repo)


@pytest.mark.parametrize(
    "text",
    [
        APPROVED.replace("**Definitions approved by Harry on 2026-12-31** (test).\n", ""),
        APPROVED.replace("**Definitions", "Not yet: **Definitions"),
        APPROVED.replace("on 2026-12-31", "on DATE"),
        APPROVED.replace("The marks.", "The definitions still need\nHarry's approval."),
        "The marks.\n\n## Results\n\n**Definitions approved by Harry on 2026-12-31**\n",
    ],
)
def test_a_file_that_does_not_state_the_approval_is_refused(repo, text):
    with pytest.raises(SystemExit, match="approv"):
        m.approved_commit(commit(repo, text), repo)


def test_the_real_definitions_state_marks_the_script_uses():
    text = " ".join((m.ROOT / m.DEFINITIONS).read_text(encoding="utf-8").split())
    for words in ("at least 99.9%", "at least 75% likely", "at least 0.70", "at most 1.25"):
        assert words in text


@pytest.mark.parametrize("name", ["src/a.py", "scripts/a.py", "docs/validation/x.md", "pixi.lock"])
def test_uncommitted_changes_are_refused(repo, name):
    commit(repo, APPROVED)
    (repo / "notes.txt").write_text("elsewhere")
    m.require_clean(repo)
    (repo / name).parent.mkdir(parents=True, exist_ok=True)
    (repo / name).write_text("x")
    with pytest.raises(SystemExit, match="uncommitted"):
        m.require_clean(repo)
    git(repo, "add", ".")
    with pytest.raises(SystemExit, match="uncommitted"):
        m.require_clean(repo)
    commit(repo)
    m.require_clean(repo)


def test_the_argument_is_required(capsys):
    with pytest.raises(SystemExit) as stop:
        m.main([])
    assert stop.value.code == 2 and "--approved-definitions" in capsys.readouterr().err


# --- the whole script on made-up files ------------------------------------------------------


def sample(i: int, kind: str = "01") -> str:
    return f"TCGA-ZZ-{i:04d}-{kind}"


def write_inputs(n: int) -> None:
    """n good tumours, every other one with TP53 broken and 17 in LOH, then one for each reason."""
    inputs = m.Inputs.standard()
    for path in (inputs.mc3, inputs.tables, inputs.ascat_segments / "x"):
        path.parent.mkdir(parents=True, exist_ok=True)
    no_mc3, filtered, no_purity, no_segments, many, no_type, metastasis = range(n, n + 7)
    segments, tables, summary, rows = [], [], [], []
    types = ["Sample\tType\tAneuploidy Score\t" + "\t".join(TAYLOR_ARMS)]

    def add(i: int, *found: dict[str, str], aliquot: str = "A-11D") -> None:
        name = f"{sample(i)}{aliquot}"
        rows.extend(f | {"Tumor_Sample_Barcode": name, "Extra": "x"} for f in found)

    for i in range(n + 7):
        kind = "06" if i == metastasis else "01"
        purity = "" if i == no_purity else f"{0.5 + i / 200}"
        tables.append((sample(i, kind), "called", purity, 2.0, 0))
        if i != no_type:
            types.append(f"{sample(i)}\tT{i % 2}\t1" + "\t0" * len(TAYLOR_ARMS))
        broken = i % 2 == 1
        for c, s, e, *cn in FLAT:
            if i != no_segments:
                value = [1.0, 0.0, 1.0] if broken and c == "17" else cn
                segments.append((sample(i, kind), {"X": "23"}.get(c, c), s, e, *value))
        case = pd.DataFrame(
            [(i, c, s, e, 1, 0 if broken and c == "17" else 1) for c, s, e, *_ in FLAT],
            columns=["sample", "chr", "startpos", "endpos", "nMajor", "nMinor"],
        )
        case.to_csv(inputs.ascat_segments / f"case{i}.segments.txt", sep="\t", index=False)
        summary.append((f"case{i}", f"{sample(i, kind)}A-01D", 0.7, "Pass" if i else "Fail"))
        if i == no_mc3:
            continue
        if i == filtered:
            add(i, mutation("TP53", "Nonsense_Mutation", FILTER="wga"))
            add(i, mutation("TP53", "Silent"), aliquot="B-11D")
            continue
        add(i, mutation("GENE1", "Silent"), mutation("RB1", "Silent"))
        if broken:
            add(i, mutation("TP53", "Nonsense_Mutation"))
        if i == many:
            add(i, *[mutation("GENE1", "Silent")] * 1000)
    add(0, mutation("TP53", "Nonsense_Mutation"), aliquot="B-11D")  # not the first aliquot
    segments.append((sample(0), "1", 1, 5, "", "", ""))
    segments.append((sample(0), "2", "", 5, 2, 1, 1))
    pd.DataFrame(
        segments,
        columns=[
            *("Sample", "Chromosome", "Start", "End"),
            *("Modal_Total_CN", "Modal_HSCN_1", "Modal_HSCN_2"),
        ],
    ).to_csv(inputs.segments, sep="\t", index=False)
    pd.DataFrame(
        tables, columns=["array", "call status", "purity", "ploidy", "Genome doublings"]
    ).to_csv(inputs.tables, sep="\t", index=False)
    pd.DataFrame(summary, columns=["name", "barcodeTumour", "purity", "QC"]).to_csv(
        inputs.ascat_summary, sep="\t", index=False
    )
    inputs.types.write_bytes("\r".join(types).encode())
    with gzip.open(inputs.mc3, "wt") as out:
        pd.DataFrame(rows).to_csv(out, sep="\t", index=False)


def test_absolute_total_is_the_sum_of_the_alleles(tmp_path: Path) -> None:
    """ABSOLUTE's own total is a separate estimate, capped at 7, that may not equal the sum."""
    file = tmp_path / "segments.txt"
    rows = [
        ("TCGA-AA-0001-01", "1", 1, 100, 1, 7, 7),  # capped
        ("TCGA-AA-0001-01", "1", 101, 200, 0, 0, 1),
        ("TCGA-AA-0001-01", "1", 201, 300, 1, 1, None),
        ("TCGA-AA-0001-01", "1", 301, 400, 1, None, 2),  # no sum: left out
    ]
    columns = ["Sample", "Chromosome", "Start", "End"]
    columns += ["Modal_HSCN_1", "Modal_HSCN_2", "Modal_Total_CN"]
    pd.DataFrame(rows, columns=columns).to_csv(file, sep="\t", index=False)
    found, dropped = m.read_absolute_segments(file, {"TCGA-AA-0001-01"})
    assert found["TCGA-AA-0001-01"]["total"].tolist() == [8, 0, 2]
    assert dropped == {"TCGA-AA-0001-01": 1}


@pytest.fixture
def run(repo, monkeypatch, tmp_path):
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    monkeypatch.setattr(m, "ROOT", repo)
    monkeypatch.setattr(m, "RESAMPLES", 20)
    approved = commit(repo, APPROVED)
    write_inputs(12)
    return approved, tmp_path / "data" / "validation" / "two_hit"


def test_the_whole_run(run):
    approved, out = run
    assert m.main(["--approved-definitions", approved, "--workers", "2"]) == 0
    text = (out / "summary.json").read_text()
    table = (out / "results.md").read_text()
    assert "TCGA" not in text + table and "NaN" not in text
    got = json.loads(text)
    assert got["approved_definitions"] == approved and len(got["sha256"]) == 9
    assert got["tumours"]["chosen_from_absolute"] == 18  # the metastasis is never chosen
    assert got["tumours"]["left_out"] == {
        "not in MC3": 1,
        "no PASS mutation in MC3": 1,
        "no ABSOLUTE purity": 1,
        "no ABSOLUTE segments": 1,
    }
    assert got["tumours"]["refused"] == {} and got["checks"]["H1"]["refused"] == {}
    assert got["tumours"]["used"] == 14
    assert got["tumours"]["left_out_of_h2_h4_h5"] == {
        "more than 1000 PASS mutations": 1,
        "no cancer type": 1,
    }
    assert got["tumours"]["not_in_h3"]["no primary ASCAT case with QC Pass"] == 1
    notes = got["tumours"]["notes"]
    assert notes["tumours used that have several MC3 aliquots"] == 1
    assert notes["tumours without a PASS mutation whose other MC3 aliquot has one"] == 1
    assert notes["tumours used with ABSOLUTE segments left out (no place or total)"] == 1
    assert notes["ABSOLUTE segments left out in the tumours used"] == 2
    checks = got["checks"]
    assert checks["H1"]["status"] == m.PASS and checks["H1"]["pairs"] == 14 * 196
    assert checks["H1"]["pairs_with_a_mutation"] == 7
    assert checks["H2"]["mutated_tumours"] == 6 and checks["H2"]["likely"] == 6
    assert checks["H2"]["status"] == m.NO_DATA  # type and mutation go together here
    assert checks["H3"]["all_tumours"]["pairs"] == 7 and checks["H3"]["status"] == m.NO_DATA
    assert checks["H5"]["status"] == m.NO_DATA and got["all_pass"] is False
    extra = got["without_a_mark"]
    assert extra["answers_per_gene"]["TP53"]["likely"] == 7
    assert len(extra["answers_per_gene"]) == 196
    assert set(extra["other_cuts"]) == {"0.65", "0.85"}
    assert set(extra["by_loh_elsewhere"]) == {"H2", "H4"}
    for name in ("H1 recount", "H2 TP53", "H3 repeatability", "H4 enrichment", "H5 control"):
        assert f"| {name} |" in table
    assert "All five pass: no." in table
    assert got["later_run"] is None and "later run" not in table
    assert got["head"] == git(m.ROOT, "rev-parse", "HEAD")
    with pytest.raises(SystemExit, match="earlier result"):
        m.main(["--approved-definitions", approved])


def refuse_one() -> None:
    """Tumour 2's segments overlap, so Onca's reader refuses it."""
    path = m.Inputs.standard().segments
    table = pd.read_csv(path, sep="\t", dtype=str)
    extra = table[table["Sample"] == sample(2)].iloc[[0]].assign(Start="5")
    pd.concat([table, extra]).to_csv(path, sep="\t", index=False)


def test_a_refused_tumour_never_lets_h1_pass(run):
    approved, out = run
    refuse_one()
    assert m.main(["--approved-definitions", approved, "--workers", "1"]) == 0
    got = json.loads((out / "summary.json").read_text())
    h1 = got["checks"]["H1"]
    assert h1["different"] == 0 and h1["pairs"] == 13 * 196 and h1["status"] == m.NO_DATA
    assert sum(h1["refused"].values()) == 1 and got["tumours"]["refused"] == h1["refused"]
    line = next(x for x in (out / "results.md").read_text().splitlines() if x.startswith("| H1"))
    assert "1 tumours refused (ABSOLUTE segments refused by Onca's reader" in line


def test_the_first_run_must_use_the_standard_folder(run, tmp_path):
    approved, _ = run
    args = ["--approved-definitions", approved, "--out", str(tmp_path / "elsewhere")]
    with pytest.raises(SystemExit, match="first run"):
        m.main(args)
    assert not (tmp_path / "elsewhere").exists()


def test_a_later_run_says_so(run, tmp_path):
    approved, out = run
    out.mkdir(parents=True)
    (out / "summary.json").write_text("{}")
    again = tmp_path / "again"
    args = ["--approved-definitions", approved, "--workers", "1", "--out", str(again)]
    assert m.main(args) == 0
    words = "a later run; the first run is the registered result"
    assert json.loads((again / "summary.json").read_text())["later_run"] == words
    assert words in (again / "results.md").read_text()
    assert (out / "summary.json").read_text() == "{}"


def test_counting_refusals_shows_only_counts_and_writes_nothing(run, monkeypatch, capsys, tmp_path):
    approved, _ = run
    refuse_one()
    for name in ("judge", "run_checks", "markdown"):
        monkeypatch.setattr(m, name, lambda *a: pytest.fail("an answer was computed"))
    monkeypatch.setattr(rules, "compute_two_hit", lambda *a: pytest.fail("an answer was computed"))
    before = sorted(tmp_path.rglob("*"))
    assert m.main(["--approved-definitions", approved, "--count-refusals", "--workers", "1"]) == 0
    assert sorted(tmp_path.rglob("*")) == before
    shown = capsys.readouterr()
    assert shown.out.splitlines() == [
        "tumours chosen: 18",
        "refused: 1",
        "  ABSOLUTE segments refused by Onca's reader: "
        "The copy-number segments failed validation: 1",
        "left out: 4",
        "  no ABSOLUTE purity: 1",
        "  no ABSOLUTE segments: 1",
        "  no PASS mutation in MC3: 1",
        "  not in MC3: 1",
    ]
    assert shown.err == ""
    (m.ROOT / m.DEFINITIONS).write_text("changed\n")
    with pytest.raises(SystemExit, match="changed"):
        m.main(["--approved-definitions", approved, "--count-refusals"])


def test_nothing_is_read_or_written_without_approval(run, monkeypatch):
    approved, out = run
    (m.ROOT / m.DEFINITIONS).write_text("changed\n")
    monkeypatch.setattr(m, "prepare", lambda *a: pytest.fail("data was read"))
    with pytest.raises(SystemExit, match="changed"):
        m.main(["--approved-definitions", approved])
    assert not out.exists()


def test_mc3_rows_kept_are_enough_for_the_same_answers(run):
    """A sample whose only PASS row is outside the panel is still judged as having mutations."""
    columns, found = m.read_mc3(m.Inputs.standard().mc3, {sample(0)})
    assert set(found) == {f"{sample(0)}A-11D", f"{sample(0)}B-11D"}
    first = found[f"{sample(0)}A-11D"]
    assert first.n_pass == 2 and [r[0] for r in first.rows] == ["GENE1", "RB1"]
    # Without a row Onca can judge, the first PASS row is kept, so it is not "no PASS row".
    with gzip.open(m.Inputs.standard().mc3, "wt") as out:
        rows = [mutation("GENE1", "Unknown"), mutation("GENE2", "Unknown")]
        pd.DataFrame(rows).assign(Tumor_Sample_Barcode=sample(0)).to_csv(out, sep="\t", index=False)
    only = m.read_mc3(m.Inputs.standard().mc3, {sample(0)})[1][sample(0)]
    assert only.n_pass == 2 and [r[0] for r in only.rows] == ["GENE1"]
    maf = pd.DataFrame(first.rows[:1], columns=columns)
    result = m.judge(tumour([], maf=maf))
    assert m.ANSWERS[result.calls["main"]["answer"][m.INDEX["APC"]]] == "no_hit"


def test_workers_leave_cores_and_memory(monkeypatch):
    assert 1 <= m.worker_count(None) <= m.MAX_WORKERS
    monkeypatch.setattr(m.os, "cpu_count", lambda: 3)
    assert m.worker_count(None) == 1
    monkeypatch.setattr(m, "FREE_MEMORY_MB", 10**9)
    assert m.worker_count(None) == 1
