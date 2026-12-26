import json
from pathlib import Path

import pytest

from onca import validation_status as vs
from onca.analysis import run_analysis
from onca.evolution.model import PathEvent
from onca.evolution.reading import _validated_events
from onca.evolution.registry import load_evolution_registry, load_wgs_addendum
from onca.independent_reference import active_ir_checks, load_ir_checks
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


# Validated after their independent-reference checks passed (results log 2026-11-10).
VALIDATED_2026_11_10 = {"wgii", "ploidy.fraction_genome_altered", "wgd.fraction_major_cn_ge_2"}
# Validated after the evolution-path checks 0 and 1 passed (results log 2026-11-21).
# evolution.timing.gain was validated on 2026-11-21 (check 1 pass at n 100) and withdrawn on
# 2026-11-28: after the doubled-genome label correction check 1 has 89 clear events (< 100).
VALIDATED_2026_11_21 = {"evolution.arm_loh"}
# It was validated again on 2026-12-03 under rule B and withdrawn on 2026-12-24: check 1w cannot
# show a wrong history (docs/validation/evolution-checks.md, correction of 2026-12-24).
VALIDATED_2026_12_09 = {"subclonal.presence"}  # check S2 (presence only) passed
# Checks V1-V4 passed; Harry confirmed this one case (docs/validation/two-hit-checks-pcawg.md).
VALIDATED_2026_12_27 = {"two_hit.likely.tp53_one_copy_wgs"}


def test_shipped_status_matches_owner_decision_2026_10_01() -> None:
    status = vs.load_validation_status()
    validated = {name for name, entry in status.items() if entry.validated}
    assert validated == {
        "ploidy",
        "wgd",
        "aneuploidy",
        "loh",
        "cin_signatures",
        "gene_cn.amplification",
        *VALIDATED_2026_11_10,
        *VALIDATED_2026_11_21,
        *VALIDATED_2026_12_09,
        *VALIDATED_2026_12_27,
    }
    assert {"gene_cn", "wgii", "cin_signatures"} <= set(status)
    for name in ("ploidy", "wgd"):
        entry = status[name]
        assert entry.caveat == DOUBLING_CAVEAT
        assert "ASCAT" in entry.evidence and "ABSOLUTE" in entry.evidence
        assert "PASS" in entry.evidence and "FAIL" in entry.evidence
    caveated = ("ploidy", "wgd", "wgii", "cin_signatures")
    uncaveated = [n for n in status if n.split(".")[0] not in caveated]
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


def test_shipped_features_validated_by_independent_reference_2026_11_10() -> None:
    status = vs.load_validation_status()
    for feature in ("ploidy.fraction_genome_altered", "wgd.fraction_major_cn_ge_2"):
        assert vs.feature_validated(feature)
        assert status[feature].evidence.startswith("independent-reference checks 2026-11-10: ")
        ir = [c for c in status[feature].checks if c.kind == "independent_reference"]
        assert ir and all(c.status == "passed" for c in ir)
    assert vs.feature_validated("ploidy.ploidy") and vs.feature_validated("aneuploidy.score")
    tools = {k for k in status if "." not in k}
    # feature keys name a known tool (evolution, subclonal and two_hit keys are stages)
    stage = ("evolution.", "subclonal.", "two_hit.")
    assert all(k.split(".", 1)[0] in tools for k in status if not k.startswith(stage))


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


# --- structured caller-check records (stage 1b, task 2) ---


def _caller_check(**over: object) -> dict[str, object]:
    base: dict[str, object] = {
        "id": "gistic_deep_deletion",
        "kind": "caller",
        "statement": "Deep deletion vs GISTIC -2",
        "status": "failed",
        "statistic": "kappa=0.286",
        "expected": "kappa >= 0.40",
        "n": 5448524,
        "run_date": "2026-10-01",
        "source": "concordance-thresholds.md, entry 2026-10-01",
    }
    base.update(over)
    return base


def _load_with_check(
    tmp_path: Path, validated: bool, **over: object
) -> dict[str, vs.FeatureStatus]:
    entry = {
        "validated": validated,
        "evidence": "e",
        "date": "2026-11-06",
        "checks": [_caller_check(**over)],
    }
    p = tmp_path / "status.json"
    p.write_text(json.dumps({"gene_cn": entry}))
    return vs._load(p)


def test_validated_with_blocking_caller_check_rejected(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="check gistic_deep_deletion failed"):
        _load_with_check(tmp_path, True)
    assert not _load_with_check(tmp_path, False)["gene_cn"].validated


def test_superseded_failed_check_does_not_block(tmp_path: Path) -> None:
    # superseded_by need not resolve to anything at load time
    loaded = _load_with_check(tmp_path, True, superseded_by="wgii_burrell_absolute")
    assert loaded["gene_cn"].validated
    assert vs.blocking_checks(loaded["gene_cn"]) == []


def test_owner_exception_does_not_block(tmp_path: Path) -> None:
    assert _load_with_check(tmp_path, True, owner_exception="owner decision 2026-10-01")


def test_not_counting_check_does_not_block(tmp_path: Path) -> None:
    assert _load_with_check(tmp_path, True, counts_toward_status=False)


def test_passed_check_does_not_block(tmp_path: Path) -> None:
    assert _load_with_check(tmp_path, True, status="passed")


def test_packaged_status_records_existing_caller_checks() -> None:
    s = vs.load_validation_status()
    gi = next(c for c in s["wgii"].checks if c.id == "wgii_vs_ascat_gi")
    assert gi.status == "failed" and gi.superseded_by == "wgii_burrell_absolute"
    assert gi.superseded_reason is not None
    assert gi.superseded_reason.startswith("wrong yardstick")
    abs_ploidy = next(c for c in s["ploidy"].checks if c.id == "ploidy_vs_absolute")
    assert abs_ploidy.owner_exception
    abs_wgd = next(c for c in s["wgd"].checks if c.id == "wgd_vs_absolute")
    assert abs_wgd.owner_exception
    cin = next(c for c in s["cin_signatures"].checks if c.id == "cin_whole_number")
    assert cin.status == "failed" and not cin.counts_toward_status
    # Everything else is a caller check, apart from the independent-reference records.
    others = {c.kind for e in s.values() for c in e.checks if c.kind != "caller"}
    assert others <= {"independent_reference"}
    ir = {
        c.id
        for k, e in s.items()
        if not k.startswith(("evolution.", "subclonal.", "two_hit."))
        for c in e.checks
        if c.kind == "independent_reference"
    }
    # Written up in docs/validation and recorded here for the label split (2026-12-27).
    written_up = {
        c.id for k, e in s.items() if k.startswith(("subclonal.", "two_hit.")) for c in e.checks
    }
    assert written_up == {
        "subclonal_s2",
        "subclonal_s1c",
        *(f"two_hit_h{i}" for i in range(1, 6)),
        *(f"two_hit_v{i}" for i in range(1, 5)),
    }
    approved = {c.id for c in active_ir_checks(load_ir_checks()) if c.approval_commit}
    assert ir == approved
    # The evolution-path records come from its own registry (recorded 2026-11-28), plus the
    # check 1w records from the approved WGS addendum (recorded 2026-12-03).
    evolution = {c.id for k, e in s.items() if k.startswith("evolution.") for c in e.checks}
    wgs = {"wgs_timing_gain_agreement", "wgs_timing_gain_kappa"}
    assert evolution == {
        "arm_loh_vs_absolute_agreement",
        "arm_loh_vs_absolute_kappa",
        "timing_gain_agreement",
        "timing_gain_kappa",
        "next_events_vs_relapse_shuffle",
        *wgs,
    }
    commits = {
        c.id: c.approval_commit
        for k, e in s.items()
        if k.startswith("evolution.")
        for c in e.checks
    }
    assert {v for i, v in commits.items() if i not in wgs} == {
        load_evolution_registry().approval_commit
    }
    assert {v for i, v in commits.items() if i in wgs} == {load_wgs_addendum().approval_commit}


def test_packaged_validated_set_unchanged_and_nothing_blocks() -> None:
    s = vs.load_validation_status()
    assert {k for k, v in s.items() if v.validated} == {
        "ploidy",
        "wgd",
        "cin_signatures",
        "aneuploidy",
        "loh",
        "gene_cn.amplification",
        *VALIDATED_2026_11_10,
        *VALIDATED_2026_11_21,
        *VALIDATED_2026_12_09,
        *VALIDATED_2026_12_27,
    }
    assert all(not vs.blocking_checks(e) for e in s.values() if e.validated)
    # deep deletion stays unvalidated: its GISTIC check still blocks
    blocking = vs.blocking_checks(s["gene_cn.deep_deletion"])
    assert [c.id for c in blocking] == ["gistic_deep_deletion"]


def test_validated_with_unchecked_counting_check_rejected(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="check gistic_deep_deletion was not checked"):
        _load_with_check(tmp_path, True, status="not checked")
    assert not _load_with_check(tmp_path, False, status="not checked")["gene_cn"].validated
    # Not counting, superseded, or covered by an owner exception: does not block.
    assert _load_with_check(tmp_path, True, status="not checked", counts_toward_status=False)
    assert _load_with_check(tmp_path, True, status="not checked", superseded_by="x")
    assert _load_with_check(tmp_path, True, status="not checked", owner_exception="owner 2026")
    loaded = _load_with_check(tmp_path, False, status="not checked")
    assert [c.id for c in vs.unchecked_checks(loaded["gene_cn"])] == ["gistic_deep_deletion"]


def test_shipped_status_has_no_unchecked_counting_check_on_validated_key() -> None:
    s = vs.load_validation_status()
    assert all(not vs.unchecked_checks(e) for e in s.values() if e.validated)


def test_wgii_carries_doubling_caveat_owner_decision_2026_11_10() -> None:
    # Harry, 2026-11-10: wGII keeps validated, with the same genome-doubling caveat as
    # ploidy, wgd and their feature keys; it reaches the summary and every comparison.
    from onca.tools.wgii import WgiiTool

    status = vs.load_validation_status()
    assert status["wgii"].validated and status["wgii"].caveat == DOUBLING_CAVEAT
    assert "owner decision 2026-11-10" in status["wgii"].evidence
    for key in ("ploidy", "wgd", "ploidy.fraction_genome_altered", "wgd.fraction_major_cn_ge_2"):
        assert status[key].caveat == DOUBLING_CAVEAT
    assert vs.tool_caveat("wgii") == DOUBLING_CAVEAT
    assert vs.feature_caveat("wgii.wgii") == DOUBLING_CAVEAT
    assert vs.feature_caveat("wgii.chromosomes_used") == DOUBLING_CAVEAT
    res = run_analysis(uniform_profile(2, 2), [WgiiTool()]).tool_results["wgii"]
    assert res.summary.endswith(f" Caveat: {DOUBLING_CAVEAT}")
    assert "method_not_validated" not in res.qc_flags


def test_timing_gain_not_validated_2026_12_24() -> None:
    # The rule B exception was withdrawn: check 1w cannot show that a label's history is wrong.
    # The recorded results themselves are unchanged.
    entry = vs.load_validation_status()["evolution.timing.gain"]
    assert entry.validated is False and entry.date == "2026-12-24"
    assert not vs.feature_method_validated("evolution.timing.gain")
    for part in ("supported 398", "unclear for 578", "disagreed with 11", "kappa 0.33"):
        assert part in entry.evidence
    assert "biased early" in entry.evidence and "late" not in entry.evidence.split()
    by_id = {c.id: c for c in entry.checks}
    for cid in ("timing_gain_agreement", "timing_gain_kappa"):
        assert by_id[cid].status == "not checked" and by_id[cid].n == 89
        assert by_id[cid].owner_exception is None
    for cid in ("wgs_timing_gain_agreement", "wgs_timing_gain_kappa"):
        assert by_id[cid].status == "passed" and by_id[cid].n == 409


def test_a_shipped_gain_label_neither_counts_nor_reads_as_validated() -> None:
    event = PathEvent(
        event_id="8q_gain", kind="gain", label="before", validated=True, counts=True, reason=""
    )
    (marked,) = _validated_events([event], [])
    assert marked.validated is False and marked.counts is False
