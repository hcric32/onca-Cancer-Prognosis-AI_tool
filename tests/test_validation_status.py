import json
from pathlib import Path

import pytest

from onca import validation_status as vs
from onca.analysis import run_analysis
from onca.known_biology import CheckOutcome
from onca.tools.base import ToolStatus
from onca.tools.genome_state import PloidyTool, WgdTool
from tests.helpers import uniform_profile


def test_status_file_drives_flags(monkeypatch: pytest.MonkeyPatch) -> None:
    assert vs.tool_validated("ploidy") and not vs.tool_validated("gene_cn")
    assert not vs.tool_validated("no_such_tool")
    assert vs.feature_validated("wgd.wgd")
    res = run_analysis(uniform_profile(2, 2), [PloidyTool(), WgdTool()])
    assert "method_not_validated" not in res.tool_results["wgd"].qc_flags
    # Flip wgd to unvalidated without code changes:
    status = dict(vs.load_validation_status())
    status["wgd"] = vs.FeatureStatus(validated=False, evidence="test", date="2026-01-01")
    monkeypatch.setattr(vs, "load_validation_status", lambda: status)
    res2 = run_analysis(uniform_profile(2, 2), [PloidyTool(), WgdTool()])
    assert "method_not_validated" in res2.tool_results["wgd"].qc_flags
    assert res2.tool_results["wgd"].summary.endswith(vs.NOT_VALIDATED_NOTE)
    assert "method_not_validated" not in res2.tool_results["ploidy"].qc_flags


def test_mark_unvalidated_is_idempotent() -> None:
    r = run_analysis(uniform_profile(1, 1), [PloidyTool()]).tool_results["ploidy"]
    once = vs.mark_unvalidated(r)
    assert vs.mark_unvalidated(once) == once


CAVEAT = "Callers can disagree on this; Onca follows the caller's solution."


def _status_with_ploidy_caveat(monkeypatch: pytest.MonkeyPatch) -> None:
    status = dict(vs.load_validation_status())
    status["ploidy"] = vs.FeatureStatus(
        validated=True, evidence="test", date="2026-01-01", caveat=CAVEAT
    )
    status["wgd"] = vs.FeatureStatus(validated=True, evidence="test", date="2026-01-01")
    monkeypatch.setattr(vs, "load_validation_status", lambda: status)


def test_caveat_is_appended_to_ok_summary(monkeypatch: pytest.MonkeyPatch) -> None:
    _status_with_ploidy_caveat(monkeypatch)
    res = run_analysis(uniform_profile(1, 1), [PloidyTool(), WgdTool()])
    assert res.tool_results["ploidy"].summary.endswith(f" Caveat: {CAVEAT}")
    assert "method_not_validated" not in res.tool_results["ploidy"].qc_flags
    assert "Caveat" not in res.tool_results["wgd"].summary
    assert vs.feature_caveat("ploidy.ploidy") == CAVEAT
    assert vs.feature_caveat("wgd.wgd") is None


def test_caveat_and_not_validated_note_both_reach_summary(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    status = dict(vs.load_validation_status())
    status["ploidy"] = vs.FeatureStatus(
        validated=False, evidence="test", date="2026-01-01", caveat=CAVEAT
    )
    monkeypatch.setattr(vs, "load_validation_status", lambda: status)
    summary = run_analysis(uniform_profile(1, 1), [PloidyTool()]).tool_results["ploidy"].summary
    assert vs.NOT_VALIDATED_NOTE in summary and summary.endswith(f" Caveat: {CAVEAT}")


def test_add_caveat_is_idempotent_and_ignores_skipped_results() -> None:
    r = run_analysis(uniform_profile(1, 1), [PloidyTool()]).tool_results["ploidy"]
    once = vs.add_caveat(r, CAVEAT)
    assert vs.add_caveat(once, CAVEAT) == once
    skipped = run_analysis(uniform_profile(1, 1), [WgdTool()]).tool_results["wgd"]
    skipped = skipped.model_copy(update={"status": ToolStatus.SKIPPED, "summary": None})
    assert vs.add_caveat(skipped, CAVEAT) == skipped


DOUBLING_CAVEAT = (
    "ASCAT and ABSOLUTE disagree on genome-doubling solutions for a minority of TCGA tumours; "
    "Onca follows ASCAT-style solutions."
)


def test_shipped_status_matches_owner_decision_2026_10_01() -> None:
    status = vs.load_validation_status()
    validated = {name for name, entry in status.items() if entry.validated}
    assert validated == {"ploidy", "wgd", "aneuploidy", "loh", "cin_signatures"}
    assert {"gene_cn", "wgii", "cin_signatures"} <= set(status)
    for name in ("ploidy", "wgd"):
        entry = status[name]
        assert entry.caveat == DOUBLING_CAVEAT
        assert "ASCAT" in entry.evidence and "ABSOLUTE" in entry.evidence
        assert "PASS" in entry.evidence and "FAIL" in entry.evidence
    uncaveated = [n for n in status if n.split(".")[0] not in ("ploidy", "wgd", "cin_signatures")]
    assert all(status[n].caveat is None for n in uncaveated)


def test_cin_validated_for_unrounded_input_only_2026_10_01() -> None:
    status = vs.load_validation_status()
    cin = status["cin_signatures"]
    assert cin.validated and cin.caveat is not None and "unrounded" in cin.caveat
    assert "PASS" in cin.evidence and "FAIL" in cin.evidence
    # Reference percentiles come from whole-number ASCAT input: never validated.
    for i in range(1, 18):
        feature = f"cin_signatures.CX{i}"
        assert not vs.feature_validated(feature)
        assert vs.feature_caveat(feature) == cin.caveat


def test_feature_key_is_checked_before_tool_key(monkeypatch: pytest.MonkeyPatch) -> None:
    status = dict(vs.load_validation_status())
    status["ploidy"] = vs.FeatureStatus(
        validated=True, evidence="tool", date="2026-01-01", caveat="tool caveat"
    )
    status["ploidy.fraction_genome_altered"] = vs.FeatureStatus(
        validated=False, evidence="feature", date="2026-01-01", caveat="feature caveat"
    )
    monkeypatch.setattr(vs, "load_validation_status", lambda: status)
    assert not vs.feature_validated("ploidy.fraction_genome_altered")  # full feature key
    assert vs.feature_caveat("ploidy.fraction_genome_altered") == "feature caveat"
    assert vs.feature_validated("ploidy.ploidy")  # falls back to the tool key
    assert vs.feature_caveat("ploidy.ploidy") == "tool caveat"
    assert vs.tool_validated("ploidy")  # the tool itself stays validated


def test_shipped_uncovered_features_are_not_validated() -> None:
    status = vs.load_validation_status()
    for feature in ("ploidy.fraction_genome_altered", "wgd.fraction_major_cn_ge_2"):
        assert not vs.feature_validated(feature)
        assert status[feature].evidence == "no pre-registered check covers this feature"
    assert vs.feature_validated("ploidy.ploidy") and vs.feature_validated("aneuploidy.score")
    tools = {k for k in status if "." not in k}
    assert all(k.split(".", 1)[0] in tools for k in status)  # feature keys name a known tool


def _outcome(**kw: object) -> CheckOutcome:
    base: dict[str, object] = dict(
        id="c1",
        output="ploidy",
        statement="TP53 loss is common",
        gene=None,
        arm=None,
        cancer_type="BRCA",
        status="passed",
        observed="1",
        expected="2",
        statistic="s",
        n=10,
        reason=None,
        run_date="2026-11-03",
        onca_version="0",
    )
    base.update(kw)
    return CheckOutcome.model_validate(base)


def test_loader_rejects_validated_with_failed_check(tmp_path: Path) -> None:
    bad = {
        "ploidy": {
            "validated": True,
            "evidence": "e",
            "date": "2026-01-01",
            "known_biology": [_outcome(status="failed").model_dump()],
        }
    }
    p = tmp_path / "status.json"
    p.write_text(json.dumps(bad))
    with pytest.raises(ValueError, match="ploidy"):
        vs._load(p)
    bad["ploidy"]["validated"] = False
    p.write_text(json.dumps(bad))
    assert not vs._load(p)["ploidy"].validated
    ok = {"ploidy": {**bad["ploidy"], "validated": True}}
    ok["ploidy"]["known_biology"] = [_outcome(status="not checked").model_dump()]
    p.write_text(json.dumps(ok))
    assert vs._load(p)["ploidy"].validated


def _patch_checks(monkeypatch: pytest.MonkeyPatch, outcomes: list[CheckOutcome]) -> None:
    status = {
        "ploidy": vs.FeatureStatus(validated=False, evidence="t", date="d", known_biology=outcomes),
        "ploidy.fraction_genome_altered": vs.FeatureStatus(
            validated=False,
            evidence="t",
            date="d",
            known_biology=[_outcome(id="f1", status="failed", gene="MYC")],
        ),
    }
    monkeypatch.setattr(vs, "load_validation_status", lambda: status)


def test_failed_checks_scoped_by_gene(monkeypatch: pytest.MonkeyPatch) -> None:
    _patch_checks(
        monkeypatch,
        [
            _outcome(id="a", status="failed", gene="TP53", arm="17p"),
            _outcome(id="b", status="failed", gene="RB1", arm="13q"),
            _outcome(id="c", status="passed", gene="TP53"),
        ],
    )
    assert {o.id for o in vs.failed_checks("ploidy")} == {"a", "b"}
    assert [o.id for o in vs.failed_checks("ploidy", gene="TP53")] == ["a"]
    assert [o.id for o in vs.failed_checks("ploidy", arm="13q")] == ["b"]
    assert {o.id for o in vs.failed_checks("ploidy.fraction_genome_altered")} == {"a", "b", "f1"}
    assert vs.failed_checks("nothing") == []


def test_known_biology_line_wording(monkeypatch: pytest.MonkeyPatch) -> None:
    _patch_checks(monkeypatch, [_outcome(id=str(i)) for i in range(3)])
    assert vs.known_biology_line("ploidy") == "Known-biology checks: 3 of 3 passed"
    assert vs.known_biology_line("nothing") is None
    _patch_checks(
        monkeypatch,
        [
            _outcome(id="1"),
            _outcome(id="2", status="failed"),
            _outcome(id="3", status="failed", cancer_type=None, statement="X"),
            _outcome(id="4", status="not checked"),
        ],
    )
    assert vs.known_biology_line("ploidy") == (
        "Known-biology checks: 1 of 3 passed; 2 failed: TP53 loss is common (BRCA); X; "
        "1 not checked"
    )


def test_shipped_status_file_obeys_strict_rule() -> None:
    for key, entry in vs.load_validation_status().items():
        if entry.validated:
            assert all(o.status != "failed" for o in entry.known_biology), key
