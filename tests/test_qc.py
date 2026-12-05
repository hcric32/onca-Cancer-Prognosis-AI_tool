"""Input-quality (QC) verdict: registry, roll-up and the first three checks."""

from __future__ import annotations

import re

import pytest

from onca.annotation import gene_panel
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.models import TumourProfile
from onca.qc import (
    NOT_RUN,
    QCCheck,
    QCStatus,
    QCVerdict,
    assess_quality,
    hd_summary,
    load_qc_registry,
    roll_up,
)
from tests.helpers import SegmentSpec, busy_profile, make_profile, uniform_profile


def chk(status: QCStatus) -> QCCheck:
    return QCCheck(
        id="x", title="x", status=status, value=None, threshold="t", sentence="s", source="src"
    )


def check(v: QCVerdict, check_id: str) -> QCCheck:
    return next(c for c in v.checks if c.id == check_id)


def profile(purity: float | None = None, ploidy: float | None = None) -> TumourProfile:
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(uniform_profile(1, 1).build, c), 2, 1, 1) for c in AUTOSOMES
    ]
    return make_profile(specs, purity=purity, ploidy=ploidy)


def with_hd(n: int) -> TumourProfile:
    """A 1+1 genome with one 0+0 segment of n bp on chromosome 2."""
    build = uniform_profile(1, 1).build
    specs: list[SegmentSpec] = []
    for c in AUTOSOMES:
        length = chromosome_length(build, c)
        if c == "2":
            specs.append((c, 1, 1000, 2, 1, 1))
            specs.append((c, 1001, 1000 + n, 0, 0, 0))
            specs.append((c, 1001 + n, length, 2, 1, 1))
        else:
            specs.append((c, 1, length, 2, 1, 1))
    return make_profile(specs)


def test_roll_up_worst_wins():
    assert roll_up([chk("passed"), chk("not_checked")]) == "passes"
    assert roll_up([chk("passed"), chk("warning")]) == "passes_with_warnings"
    assert roll_up([chk("warning"), chk("failed"), chk("not_checked")]) == "fails"


def test_registry_approved():
    from onca.qc import DRAFT_NOTE, verdict_line

    r = load_qc_registry()
    assert r.approval_commit is not None
    assert re.fullmatch(r"[0-9a-f]{7,40}", r.approval_commit)
    assert r.checks["noisy_profile"].thresholds["hd_count"] == 12
    v = assess_quality(busy_profile(), None)
    assert v.thresholds_approved is True
    assert DRAFT_NOTE not in verdict_line(v)
    assert "draft thresholds" not in verdict_line(v)
    assert r.checks["noisy_profile"].thresholds["hd_total_mb"] == 25
    assert {f.gene for f in r.fragile_sites["GRCh38"]} >= {"FHIT", "WWOX", "MACROD2"}


def test_low_purity_statuses():
    assert check(assess_quality(profile(purity=0.15), None), "low_purity").status == "warning"
    v = assess_quality(profile(purity=0.35), None)
    assert check(v, "low_purity").status == "passed" and v.deep_deletion_purity_note
    v = assess_quality(profile(purity=None), None)
    assert check(v, "low_purity").status == "not_checked"
    assert check(v, "low_purity").reason == "purity not supplied"
    assert not v.deep_deletion_purity_note


def test_near_normal_flags_flat_profile():
    assert check(assess_quality(uniform_profile(1, 1), None), "near_normal").status == "warning"
    assert check(assess_quality(busy_profile(), None), "near_normal").status == "passed"


def fit(p: TumourProfile) -> QCCheck:
    return check(assess_quality(p, None), "impossible_fit")


def test_impossible_fit_modal_major_zero_rule_alone():
    # major 0.4 rounds to 0 but total 0.8 rounds to 1, so no segment counts as a deletion
    c = fit(uniform_profile(0.4, 0.4))
    assert c.status == "failed" and "no copy of either parental allele" in c.sentence
    assert c.value == 0


def test_impossible_fit_largest_deletion_rule_alone():
    c = fit(with_hd(21_000_000))
    assert c.status == "failed" and "largest homozygous deletion" in c.sentence


def test_impossible_fit_ploidy_rule_alone():
    # supplied ploidy 3.0 vs segment ploidy 2.0; nothing else is wrong with the profile
    c = fit(profile(ploidy=3.0))
    assert c.status == "failed" and "supplied ploidy" in c.sentence
    assert fit(profile(ploidy=2.3)).status == "passed"


def test_impossible_fit_clean_profile_passes():
    assert fit(busy_profile()).status == "passed"


def test_fragile_sites_match_gene_panel_for_both_builds():
    reg = load_qc_registry()
    for build in GenomeBuild:
        panel = {g.gene: g for g in gene_panel(build)}
        checked = 0
        for site in reg.fragile_sites[build.value]:
            g = panel.get("PRKN" if site.gene == "PARK2" else site.gene)
            if g is None:
                continue  # not in the panel (MACROD2, DMD)
            assert (site.chromosome, site.start, site.end) == (g.chromosome, g.start, g.end)
            checked += 1
        assert checked == 4


def test_verdict_lists_not_run_and_approved_flag():
    v = assess_quality(busy_profile(), None)
    assert v.not_run == list(NOT_RUN) and v.thresholds_approved is True


def test_impossible_fit_total_and_arm_rules():
    build = uniform_profile(1, 1).build
    # three 15 Mb deletions: each under the 20 Mb limit, 45 Mb in total
    specs: list[SegmentSpec] = []
    for c in AUTOSOMES:
        length = chromosome_length(build, c)
        if c in ("2", "3", "4"):
            specs += [(c, 1, 15_000_000, 0, 0, 0), (c, 15_000_001, length, 2, 1, 1)]
        else:
            specs.append((c, 1, length, 2, 1, 1))
    c_total = check(assess_quality(make_profile(specs), None), "impossible_fit")
    assert c_total.status == "failed" and "in total" in c_total.sentence
    # one 19 Mb deletion alone is under every limit
    assert check(assess_quality(with_hd(19_000_000), None), "impossible_fit").status == "passed"


def test_impossible_fit_arm_rule():
    build = uniform_profile(1, 1).build
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(build, c), 2, 1, 1) for c in AUTOSOMES if c != "21"
    ]
    # 21q spans 13.0-46.7 Mb; a 19 Mb deletion inside it is 56% of the arm, under the 20 Mb limit
    specs += [
        ("21", 1, 13_000_000, 2, 1, 1),
        ("21", 13_000_001, 32_000_000, 0, 0, 0),
        ("21", 32_000_001, 46_709_983, 2, 1, 1),
    ]
    c = check(assess_quality(make_profile(specs), None), "impossible_fit")
    assert c.status == "failed" and "Arm 21q" in c.sentence


def test_near_normal_allele_free_uses_total_cn():
    build = uniform_profile(1, 1).build
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(build, c), 2, None, None) for c in AUTOSOMES
    ]
    c = check(assess_quality(make_profile(specs), None), "near_normal")
    assert c.status == "warning" and "total copy number" in c.sentence


def noisy_cut() -> int:
    return int(load_qc_registry().checks["noisy_profile"].thresholds["hd_count"])


def _profile_with_hds(
    hds: list[tuple[str, int, int]], source_format: str = "ascat"
) -> TumourProfile:
    """A 1+1 genome with the given 0+0 segments (chromosome, start, end), no overlaps."""
    build = uniform_profile(1, 1).build
    specs: list[SegmentSpec] = []
    for c in AUTOSOMES:
        cursor = 1
        for _, s, e in sorted((h for h in hds if h[0] == c), key=lambda h: h[1]):
            if s > cursor:
                specs.append((c, cursor, s - 1, 2, 1, 1))
            specs.append((c, s, e, 0, 0, 0))
            cursor = e + 1
        length = chromosome_length(build, c)
        if cursor <= length:
            specs.append((c, cursor, length, 2, 1, 1))
    return make_profile(specs).model_copy(update={"source_format": source_format})


def many_hds(n: int, size: int = 50_000, source_format: str = "ascat") -> TumourProfile:
    """1+1 genome with n 0+0 segments of `size` bp spread over the autosomes, away from fragile
    sites."""
    hds = []
    for i in range(n):
        c = AUTOSOMES[i % len(AUTOSOMES)]
        start = 1_000_000 + (i // len(AUTOSOMES)) * (size + 1_000_000)
        hds.append((c, start, start + size - 1))
    return _profile_with_hds(hds, source_format)


def fragile_hds(n: int) -> TumourProfile:
    """n small HDs inside the GRCh38 WWOX, FHIT and MACROD2 spans."""
    sites = [
        s
        for s in load_qc_registry().fragile_sites["GRCh38"]
        if s.gene in ("WWOX", "FHIT", "MACROD2")
    ]
    hds = []
    for i in range(n):
        site = sites[i % len(sites)]
        start = site.start + 10_000 + (i // len(sites)) * 60_000
        hds.append((site.chromosome, start, start + 49_999))
    return _profile_with_hds(hds)


def total_only_profile() -> TumourProfile:
    p = busy_profile()
    segs = tuple(s.model_copy(update={"major_cn": None, "minor_cn": None}) for s in p.segments)
    return p.model_copy(update={"segments": segs})


def test_noisy_count_warns_then_fails():
    cut = noisy_cut()
    assert check(assess_quality(many_hds(cut), None), "noisy_profile").status == "warning"
    assert check(assess_quality(many_hds(3 * cut), None), "noisy_profile").status == "failed"
    assert check(assess_quality(many_hds(cut - 1), None), "noisy_profile").status == "passed"


def test_fragile_site_hds_do_not_count():
    v = assess_quality(fragile_hds(20), None)
    assert check(v, "noisy_profile").status == "passed"
    summary = hd_summary(fragile_hds(20))
    assert summary.count == 20
    assert summary.count_non_fragile == 0


def test_noisy_total_length_rule():
    v = assess_quality(many_hds(3, size=9_000_000), None)
    assert check(v, "noisy_profile").status == "warning"


def test_count_rule_not_checked_for_possibly_targeted_input():
    c = check(assess_quality(many_hds(60, source_format="cnvkit"), None), "noisy_profile")
    assert c.status == "not_checked" and "targeted" in (c.reason or "")


def test_targeted_input_still_gets_total_length_rule():
    v = assess_quality(many_hds(3, size=9_000_000, source_format="facets"), None)
    assert check(v, "noisy_profile").status == "warning"


def test_non_snp6_formats_note_calibration():
    c = check(assess_quality(many_hds(noisy_cut(), source_format="purple"), None), "noisy_profile")
    assert c.status == "warning"
    assert "calibrated on SNP6 arrays" in c.sentence


def test_hd_summary_totals():
    s = hd_summary(many_hds(4, size=100_000))
    assert (s.count, s.total_bp, s.largest_bp) == (4, 400_000, 100_000)


def test_quiet_undoubled_tumour_not_ambiguous():
    v = assess_quality(uniform_profile(1, 1), False)
    assert check(v, "doubling_ambiguity").status == "passed"


def test_all_even_doubled_profile_is_ambiguous():
    v = assess_quality(uniform_profile(2, 2), True)
    assert check(v, "doubling_ambiguity").status == "warning"


def test_rules_disagree_is_ambiguous():
    # Onca says yes but the modal and PURPLE rules say no
    v = assess_quality(uniform_profile(1, 1), True)
    assert check(v, "doubling_ambiguity").status == "warning"


def test_modal_and_purple_disagree_without_wgd_call():
    # 55% of each chromosome has major 2 (modal rule: doubled), 45% has major 0, so the mean
    # major is 1.1, below the PURPLE cut-off (PURPLE rule: not doubled).
    build = uniform_profile(1, 1).build
    specs: list[SegmentSpec] = []
    for c in AUTOSOMES:
        length = chromosome_length(build, c)
        cut = int(length * 0.55)
        specs.append((c, 1, cut, 4, 2, 2))
        specs.append((c, cut + 1, length, 0, 0, 0))
    v = assess_quality(make_profile(specs), None)
    assert check(v, "doubling_ambiguity").status == "warning"


def test_allele_free_input_not_checked():
    v = assess_quality(total_only_profile(), None)
    c = check(v, "doubling_ambiguity")
    assert c.status == "not_checked"
    assert c.reason == "input has no allele-specific copy number"
    assert check(v, "near_normal").status in ("passed", "warning")


def test_doubling_sentence_states_limit():
    c = check(assess_quality(uniform_profile(1, 1), False), "doubling_ambiguity")
    assert "Onca cannot detect an undoubled call that should be doubled." in c.sentence


def test_check_order():
    ids = [c.id for c in assess_quality(uniform_profile(1, 1), None).checks]
    assert ids == [
        "impossible_fit",
        "noisy_profile",
        "doubling_ambiguity",
        "low_purity",
        "near_normal",
    ]


def x_only_profile() -> TumourProfile:
    n = chromosome_length(GenomeBuild.GRCH38, "X")
    return make_profile([("X", 1, n, 2, 1, 1)], purity=0.5)


def test_no_autosome_profile_does_not_raise():
    v = assess_quality(x_only_profile(), None)
    assert v.verdict == "passes"
    for cid in ("impossible_fit", "noisy_profile", "doubling_ambiguity", "near_normal"):
        c = check(v, cid)
        assert c.status == "not_checked" and c.reason == "no autosomal segments", cid
    assert check(v, "low_purity").status == "passed"


def test_passing_impossible_fit_has_no_score_value():
    c = check(assess_quality(busy_profile(), None), "impossible_fit")
    assert c.status == "passed" and c.value is None


def test_doubling_sentence_is_plain_english():
    v = assess_quality(uniform_profile(1, 1), True)
    sentence = check(v, "doubling_ambiguity").sentence
    assert "the doubling rules disagree" in sentence
    assert "PURPLE" not in sentence and "major rule" not in sentence
    assert "a count of chromosomes with extra copies" in sentence
    assert "the most common copy state" in sentence


def _even_doubled_with_zero_alleles() -> TumourProfile:
    """A doubled-looking profile: 2+2 everywhere except 10% of each chromosome at 4+0. The
    allele-at-0 share is 10% (above its 2% mark) and the odd/even share is 0% (below 5%), so
    only the odd/even rule warns (the TCGA-CG-4305 pattern)."""
    build = uniform_profile(1, 1).build
    specs: list[SegmentSpec] = []
    for c in AUTOSOMES:
        length = chromosome_length(build, c)
        cut = int(length * 0.9)
        specs.append((c, 1, cut, 4, 2, 2))
        specs.append((c, cut + 1, length, 4, 4, 0))
    return make_profile(specs)


def test_doubling_check_names_both_measures():
    from onca.qc import DOUBLING_ODD_EVEN_NAME, DOUBLING_ZERO_NAME, check_value_name

    c = check(assess_quality(_even_doubled_with_zero_alleles(), True), "doubling_ambiguity")
    assert c.status == "warning"
    assert "only 0.0% of the genome has one odd and one even allele" in c.sentence
    assert "has an allele at 0, so" not in c.sentence  # 10% is above the 2% mark
    # `value` stays the allele-at-0 share, and says so; the odd/even share is stored beside it
    assert c.value == pytest.approx(0.1, abs=0.001)
    assert check_value_name(c) == DOUBLING_ZERO_NAME
    assert [(m.id, m.name, m.value, m.value_kind) for m in c.measures] == [
        ("odd_even", DOUBLING_ODD_EVEN_NAME, 0.0, "fraction")
    ]


def test_doubling_check_table_names_each_value():
    from onca.qc import check_table_markdown

    v = assess_quality(_even_doubled_with_zero_alleles(), True)
    row = next(r for r in check_table_markdown(v) if r.startswith("| Genome-doubling"))
    assert "share of the genome with an allele at 0: 0.1" in row
    assert "share of the genome with one odd and one even allele: 0.0" in row


def test_single_measure_checks_have_no_extra_measures():
    v = assess_quality(uniform_profile(1, 1), None)
    assert all(c.measures == [] for c in v.checks if c.id != "doubling_ambiguity")
