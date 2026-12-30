"""One tumour's arm changes beside those of TCGA tumours without genome doubling."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest

from onca.annotation import TAYLOR_ARMS
from onca.annotation import arms as genome_arms
from onca.evidence.build import run_analysis_with_evidence
from onca.genome import AUTOSOMES, GenomeBuild
from onca.how_common import HowCommon, NotDoubledArms, compute_how_common
from onca.results import AnalysisResults
from onca.tools.base import ToolStatus
from onca.tools.registry import default_tools
from tests.helpers import make_profile
from tests.test_cin_signatures import FakeBackend

OLD_RESULTS = Path(__file__).parent / "data" / "results_pre_qc.json"
DATA = NotDoubledArms.model_validate(
    {
        "version": "test-1",
        "built_from": "test",
        "absolute_known": 100,
        "absolute_doubled": 8,
        "types": {
            t: {
                "n": n,
                "no_change": 3,
                "arms": {
                    a: {"gain": i, "loss": n - i if t == "LIHC" else 0, "n": n}
                    for i, a in enumerate(TAYLOR_ARMS)
                },
            }
            for t, n in (("LIHC", 100), ("ACC", 39), ("READ", 40))
        },
    }
)
Copies = tuple[float, float, float]


def profile_with(arms: dict[str, Copies], base: Copies = (2.0, 1.0, 1.0), **kw: Any) -> Any:
    """Every autosomal arm at `base`, except the named ones: (total, major, minor) copies."""
    return make_profile(
        [
            (a.chromosome, a.start, a.end, *arms.get(a.name, base))
            for a in genome_arms(GenomeBuild.GRCH38)
            if a.chromosome in AUTOSOMES
        ],
        **kw,
    )


def analyse(profile: Any, cancer_type: str | None = "LIHC", **kw: Any) -> AnalysisResults:
    return run_analysis_with_evidence(
        profile, default_tools(FakeBackend()), cancer_type=cancer_type, sensitivity=False, **kw
    )[0]


GAIN, LOSS = (3.0, 2.0, 1.0), (1.0, 1.0, 0.0)
PLAIN = analyse(profile_with({"1q": GAIN, "17p": LOSS}))


def _row(arm: str, cn: float | None, call: str = "neutral", margin: float | None = 0.1) -> dict:
    return {"arm": arm, "weighted_cn": cn, "call": call, "margin": margin}


def _compute(
    rows: list[dict], results: AnalysisResults = PLAIN, baseline: int | None = 2
) -> HowCommon:
    return compute_how_common(results, rows, baseline, DATA)


def test_saved_with_the_analysis_for_a_tumour_without_doubling() -> None:
    h = PLAIN.how_common
    assert h is not None and h.status == "shown"
    assert [(r.arm, r.change, r.k, r.n, r.copies) for r in h.rows] == [
        ("1q", "gain", 133, 198, 3.0),
        ("17p", "loss", 93, 198, 1.0),
    ]
    assert (h.n, h.no_change, h.cancer_type) == (198, 5, "LIHC")
    assert AnalysisResults.model_validate_json(PLAIN.model_dump_json()).how_common == h


def test_the_half_copy_rule_and_genome_order() -> None:
    rows = [_row("17p", 1.5), _row("8q", 2.5), _row("3p", 2.49), _row("1q", 3.0), _row("4p", 1.51)]
    h = _compute(rows)
    assert [(r.arm, r.change) for r in h.rows] == [("1q", "gain"), ("8q", "gain"), ("17p", "loss")]
    shares = [r.k / r.n for r in h.rows]
    assert shares != sorted(shares, reverse=True)  # genome order, not how common


def test_an_arm_with_too_little_data_is_named_and_is_not_no_change() -> None:
    h = _compute([_row("1q", 3.0), _row("9p", 0.4, "not_called", None)])
    assert [r.arm for r in h.rows] == ["1q"] and "9p" in h.not_covered and "1q" not in h.not_covered
    assert _compute([_row("9p", 0.4, "not_called", None)]).status == "no_arm"
    assert _compute([]).status == "no_arm"


def test_disagreement_with_the_arm_call_is_kept_both_ways() -> None:
    h = _compute([_row("1q", 2.6, "not_called"), _row("8q", 3.0, "gain"), _row("16p", 1.6, "loss")])
    assert [(r.arm, r.onca_call) for r in h.rows] == [("1q", "not_called"), ("8q", None)]
    assert h.only_onca_call == ["16p loss"]


def test_no_change_and_a_change_no_tcga_tumour_has() -> None:
    assert _compute([_row("1q", 2.0)]).status == "no_change"
    first = _compute([_row(TAYLOR_ARMS[0], 3.0)]).rows[0]
    assert (first.k, first.n) == (0, 100)


@pytest.mark.parametrize(
    ("cancer_type", "status"),
    [
        (None, "no_type"),
        ("PANCAN", "no_type"),
        ("my own type", "no_type"),
        ("ACC", "small_type"),
        ("READ", "shown"),
    ],
)
def test_cancer_type(cancer_type: str | None, status: str) -> None:
    results = PLAIN.model_copy(update={"cancer_type": cancer_type})
    h = _compute([_row("1q", 3.0)], results)
    assert h.status == status and bool(h.rows) is (status == "shown")
    assert h.cancer_type in (None, "ACC", "READ")  # never the user's own words
    assert h.n == {"ACC": 39, "READ": 40}.get(str(cancer_type), 0)


def _wgd(**changes: Any) -> AnalysisResults:
    wgd = PLAIN.tool_results["wgd"].model_copy(update=changes)
    return PLAIN.model_copy(update={"tool_results": {**PLAIN.tool_results, "wgd": wgd}})


def test_reasons_it_is_not_shown() -> None:
    rows = [_row("1q", 3.0)]
    wgd = PLAIN.tool_results["wgd"]
    data = dict(wgd.data or {})
    without = {k: v for k, v in PLAIN.tool_results.items() if k != "wgd"}
    assert PLAIN.qc is not None
    failed = PLAIN.model_copy(update={"qc": PLAIN.qc.model_copy(update={"verdict": "fails"})})
    cases = {
        "not_run": _compute(rows, PLAIN.model_copy(update={"tool_results": without})),
        "not_called": _compute(rows, _wgd(data=None)),
        "doubled": _compute(rows, _wgd(data={**data, "wgd": True})),
        "borderline": _compute(rows, _wgd(qc_flags=["wgd_borderline"])),
        "qc_failed": _compute(rows, failed),
        "ploidy": _compute(rows, baseline=3),
    }
    for status, h in cases.items():
        assert (h.status, h.rows, h.only_onca_call) == (status, [], [])


def test_custom_doubling_settings_are_not_compared() -> None:
    h = analyse(profile_with({"1q": GAIN}), params={"wgd": {"wgd.fraction": 0.4}}).how_common
    assert h is not None and (h.status, h.rows) == ("custom", [])


def test_a_doubled_tumour_with_custom_settings_stays_doubled() -> None:
    params = {"aneuploidy": {"arm.min_coverage": 0.3}}
    h = analyse(profile_with({}, base=(4.0, 2.0, 2.0)), params=params).how_common
    assert h is not None and h.status == "doubled"


def test_a_failed_arm_tool_is_not_called_too_little_data() -> None:
    arms = PLAIN.tool_results["aneuploidy"].model_copy(update={"status": ToolStatus.FAILED})
    results = PLAIN.model_copy(update={"tool_results": {**PLAIN.tool_results, "aneuploidy": arms}})
    assert _compute([], results).status == "not_run"


def test_custom_arm_settings_are_not_compared() -> None:
    params = {"aneuploidy": {"arm.min_coverage": 0.3}}
    h = analyse(profile_with({"1q": GAIN}), params=params).how_common
    assert h is not None and (h.status, h.rows) == ("custom", [])


def test_doubled_and_near_three_copies_in_a_whole_analysis() -> None:
    doubled = analyse(profile_with({}, base=(4.0, 2.0, 2.0))).how_common
    six = {f"{c}{arm}": (6.0, 3.0, 3.0) for c in "1234" for arm in "pq"}
    near_three = analyse(profile_with(six)).how_common  # ploidy about 3, a quarter of it high
    assert doubled is not None and doubled.status == "doubled"
    assert near_three is not None and near_three.status == "ploidy"


def test_old_results_have_none_and_another_type_is_dropped() -> None:
    old = AnalysisResults.model_validate_json(OLD_RESULTS.read_text(encoding="utf-8"))
    assert old.how_common is None
    swapped = PLAIN.model_dump(mode="json") | {"cancer_type": "BRCA"}
    assert AnalysisResults.model_validate(swapped).how_common is None
