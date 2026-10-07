from onca.evidence.build import run_analysis_with_evidence
from onca.tools.registry import default_tools
from tests.evidence.test_wgd_evidence import _profile as wgd_profile
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend


def _bundle(prof, params=None):  # type: ignore[no-untyped-def]
    return run_analysis_with_evidence(prof, default_tools(FakeBackend()), params=params)[1]


def test_clear_wgd_holds() -> None:
    f = next(x for x in _bundle(wgd_profile(0.9)).findings if x.id == "wgd")
    assert f.sensitivity.status == "holds" and f.sensitivity.tested


def test_borderline_wgd_changes_under_threshold_nudge() -> None:
    f = next(x for x in _bundle(wgd_profile(0.53)).findings if x.id == "wgd")
    assert f.sensitivity.status == "changes"
    assert any(lbl.startswith("wgd.fraction") for lbl in f.sensitivity.changed_at)


def test_out_of_range_nudge_is_not_checked_and_others_run() -> None:
    b = _bundle(busy_profile(), {"aneuploidy": {"arm.altered_fraction": 1.0}})
    rows = [
        r
        for r in b.tables["sensitivity"]
        if r["parameter"] == "arm.altered_fraction" and r["tested_value"] > 1.0
    ]
    assert rows and all(r["holds"] == "not_checked" and "allowed range" in r["note"] for r in rows)
    assert any(
        r["parameter"] == "ploidy" and r["holds"] != "not_checked" for r in b.tables["sensitivity"]
    )


def test_purity_recorded_as_not_applicable() -> None:
    rows = [r for r in _bundle(busy_profile()).tables["sensitivity"] if r["parameter"] == "purity"]
    assert len(rows) == 1 and "no M1 call depends on purity" in rows[0]["note"]


def test_continuous_and_cin_findings_not_checked() -> None:
    b = _bundle(busy_profile())
    for f in b.findings:
        if f.id in {"ploidy", "fga", "wgii"} or f.id.startswith("cin:"):
            assert f.sensitivity.status == "not_checked"


def test_manifest_grid_and_row_count_recorded() -> None:
    b = _bundle(busy_profile())
    assert b.manifest.sensitivity_grid
    assert b.manifest.tables["sensitivity"].rows == len(b.tables["sensitivity"])
