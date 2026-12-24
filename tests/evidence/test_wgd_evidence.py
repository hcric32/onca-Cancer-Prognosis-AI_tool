import pytest

from onca.evidence.segments import segment_id
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.tools.genome_state import WgdTool
from tests.helpers import make_profile


def _profile(doubled_share: float):  # type: ignore[no-untyped-def]
    """Each autosome: first `doubled_share` of its length major 2, rest major 1."""
    specs = []
    for c in AUTOSOMES:
        n = chromosome_length(GenomeBuild.GRCH38, c)
        cut = max(1, int(n * doubled_share))
        specs.append((c, 1, cut, 3.0, 2.0, 1.0))
        if cut < n:
            specs.append((c, cut + 1, n, 2.0, 1.0, 1.0))
    return make_profile(specs)


@pytest.mark.parametrize(("share", "call", "sign"), [(0.7, "yes", 1), (0.3, "no", -1)])
def test_wgd_margin_sign_matches_call(share: float, call: str, sign: int) -> None:
    out = WgdTool().run(_profile(share), {})
    assert out.evidence is not None
    f = next(x for x in out.evidence.findings if x.id == "wgd")
    assert f.call == call and (f.margin or 0) * sign > 0
    assert f.threshold == 0.5 and f.margin_units == "fraction of autosomal genome"
    assert f.value == pytest.approx(out.data["fraction_major_cn_ge_2"], abs=1e-4)


def test_exactly_on_cutoff_is_no_and_borderline() -> None:
    prof = make_profile([("1", 1, 1000, 3.0, 2.0, 1.0), ("2", 1, 1000, 2.0, 1.0, 1.0)])
    out = WgdTool().run(prof, {})
    assert out.evidence is not None
    f = out.evidence.findings[0]
    assert f.call == "no" and f.margin == 0.0 and f.borderline is True


def test_pointer_lists_doubled_segments() -> None:
    prof = make_profile([("1", 1, 1000, 3.0, 2.0, 1.0), ("2", 1, 3000, 2.0, 1.0, 1.0)])
    out = WgdTool().run(prof, {})
    assert out.evidence is not None
    f = out.evidence.findings[0]
    assert f.evidence[0].table == "segments" and f.evidence[0].keys == [segment_id(0)]
    assert "major_cn >= 1.5" in f.rule and "Bielski" in f.source.citation


def test_fractional_major_copy_number_counts_from_one_and_a_half_and_the_text_says_so() -> None:
    # 1.5 counts as doubled and 1.49 does not: 2000 of 3000 bases.
    prof = make_profile([("1", 1, 2000, 2.5, 1.5, 1.0), ("2", 1, 1000, 2.49, 1.49, 1.0)])
    out = WgdTool().run(prof, {})
    assert out.data["wgd"] is True and out.data["fraction_major_cn_ge_2"] == 0.6667
    assert "at 1.5 or more (2 or more after rounding)" in WgdTool.citation
    assert "whole-number copy number only" in WgdTool.citation


def test_custom_cutoff_reflected_in_rule_and_threshold() -> None:
    out = WgdTool().run(_profile(0.6), {"wgd.fraction": 0.65})
    assert out.evidence is not None
    f = out.evidence.findings[0]
    assert f.threshold == 0.65 and f.call == "no" and "(custom; standard 50%)" in f.rule
