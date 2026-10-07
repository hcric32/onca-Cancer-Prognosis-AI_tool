import math

import pytest

from onca.annotation import arms
from onca.genome import GenomeBuild
from onca.tools.aneuploidy import AneuploidyTool
from tests.helpers import make_profile


def _arm(name: str):  # type: ignore[no-untyped-def]
    return next(a for a in arms(GenomeBuild.GRCH38) if a.name == name)


def _one_arm_profile(name: str, gained_share: float):  # type: ignore[no-untyped-def]
    a = _arm(name)
    cut = a.start + math.ceil(round(a.length * gained_share, 6)) - 1
    specs = [(a.chromosome, a.start, cut, 3.0, 2.0, 1.0)]
    if cut < a.end:
        specs.append((a.chromosome, cut + 1, a.end, 2.0, 1.0, 1.0))
    # baseline 2: add diploid mass elsewhere so ploidy rounds to 2
    specs.append(("2", 1, 200_000_000, 2.0, 1.0, 1.0))
    return make_profile(specs)


def _row(out, name):  # type: ignore[no-untyped-def]
    return next(r for r in out.evidence.arms if r["arm"] == name)


@pytest.mark.parametrize(
    ("share", "call", "sign"),
    [(0.9, "gain", 1), (0.1, "neutral", 1), (0.5, "not_called", -1)],
)
def test_arm_call_and_margin_sign(share: float, call: str, sign: int) -> None:
    out = AneuploidyTool().run(_one_arm_profile("8q", share), {})
    row = _row(out, "8q")
    assert row["call"] == call == out.data["calls"]["8q"]
    assert row["margin"] * sign > 0


def test_exactly_80_percent_is_gain_with_zero_margin_and_borderline() -> None:
    out = AneuploidyTool().run(_one_arm_profile("8q", 0.8), {})
    row = _row(out, "8q")
    assert row["call"] == "gain"
    assert row["margin"] == pytest.approx(0.0, abs=1e-6) and row["borderline"] is True


def test_low_coverage_arm_has_no_margin() -> None:
    out = AneuploidyTool().run(_one_arm_profile("8q", 0.9), {})
    row = _row(out, "17p")  # not covered at all
    assert row["call"] == "not_called" and row["margin"] is None and row["called"] is False


def test_findings_consistent_with_data() -> None:
    out = AneuploidyTool().run(_one_arm_profile("8q", 0.9), {})
    by_id = {f.id: f for f in out.evidence.findings}
    assert len([i for i in by_id if i.startswith("arm:")]) == 39
    assert by_id["aneuploidy_score"].value == out.data["score"]
    gained = [r["arm"] for r in out.evidence.arms if r["call"] == "gain"]
    assert gained == out.data["gained_arms"]
    assert by_id["arm:8q"].evidence[0].table == "segments"
    assert "80%" in by_id["arm:8q"].rule and "Taylor" in by_id["arm:8q"].source.citation


def test_param_text() -> None:
    from onca.evidence.model import param_text

    assert param_text("arm.altered_fraction", 0.8) == "80%"
    assert param_text("gene.gain_offset", 0.5) == "0.5"
