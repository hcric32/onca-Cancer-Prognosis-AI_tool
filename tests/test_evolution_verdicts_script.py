"""Tests for the evolution verdict runner (synthetic summaries, no data, no network). Marks are
read from the registry, so every expectation below is derived from the registry entry it cites."""

import json
from importlib.resources import files
from pathlib import Path
from typing import Any

import pytest

from onca.evolution.registry import (
    CheckOutcomeText,
    EvolutionCheck,
    load_evolution_registry,
    load_wgs_addendum,
)
from onca.validation_status import FeatureStatus, RecordedCheck, _load
from scripts.validation import evolution_verdicts as ev

REG = load_evolution_registry()


def mark(check_id: str, field: str = "min_value") -> Any:
    return getattr(next(c for c in REG.checks if c.id == check_id), field)


def arm_loh(agreement: float = 0.9, kappa: float = 0.8, n: int = 150) -> dict[str, Any]:
    return {"all": {"agreement": agreement, "kappa": kappa, "n_tumours": n, "n_arms": 20 * n}}


def timing(
    agreement: float = 0.9,
    kappa: float = 0.7,
    n_events: int = 150,
    n_tumours: int = 30,
    classes: tuple[int, int] = (80, 70),
    before: tuple[int, int, float] = (20, 18, 0.001),
    after: tuple[int, int, float] = (20, 17, 0.002),
) -> dict[str, Any]:
    def tier(t: tuple[int, int, float]) -> dict[str, Any]:
        n, k, p = t
        return {"n_events": n, "n_match": k, "share": k / n, "sign_test_p": p}

    return {
        "cohort": "pcawg",  # only read by check 1w (cohort guard); ignored for checks 1 and 2
        "check1": {
            "gain": {
                "agreement": agreement,
                "kappa": kappa,
                "n_events": n_events,
                "n_tumours": n_tumours,
                "n_by_timing_class": {"before": classes[0], "after": classes[1]},
            }
        },
        "check2": {"pooled": {"before": tier(before), "after": tier(after)}},
    }


def source(
    wgd: tuple[float, float, int] = (0.95, 0.9, 480),
    events: tuple[float, float, int] = (0.92, 0.8, 220),
    max_share: float = 0.05,
    n_compared: int = 480,
) -> dict[str, Any]:
    return {
        "n_compared": n_compared,
        "gates": {
            "wgd": {"agreement": wgd[0], "kappa": wgd[1], "n": wgd[2]},
            "events": {
                "agreement": events[0],
                "kappa": events[1],
                "n_doubled_both": events[2],
                "one_sided": {"max_share": max_share},
            },
        },
    }


def relapse(p: float = 0.01, n: int = 60, evaluable: bool = True) -> dict[str, Any]:
    return {
        "evaluable": evaluable,
        "n_shuffle_informative": n,
        "hit_rate": 0.5,
        "cross_patient_shuffle": {"null_mean": 0.3, "p_value": p, "n_pairs": n},
    }


def summaries(**over: Any) -> dict[str, Any]:
    base = {"0": arm_loh(), "1": timing(), "2": timing(), "3": relapse(), "3a": source()}
    base.update(over)
    return base


def outcome(group: str, **over: Any) -> str:
    return str(ev.decide_all(summaries(**over), REG)["groups"][group]["outcome"])


def stat(result: dict[str, Any], group: str, check_id: str) -> dict[str, Any]:
    return next(s for s in result["groups"][group]["statistics"] if s["id"] == check_id)


def test_everything_passes_with_good_numbers() -> None:
    res = ev.decide_all(summaries(), REG)
    assert {g: d["outcome"] for g, d in res["groups"].items()} == dict.fromkeys(
        ["0", "1", "2", "3", "3a"], "pass"
    )


def test_each_verdict_cites_its_registry_entry_and_marks() -> None:
    res = ev.decide_all(summaries(), REG)
    s = stat(res, "0", "arm_loh_vs_absolute_agreement")
    assert s["registry_entry"]["id"] == "arm_loh_vs_absolute_agreement"
    assert s["registry_entry"]["min_value"] == mark("arm_loh_vs_absolute_agreement")
    assert s["registry_entry"]["min_n"] == mark("arm_loh_vs_absolute_agreement", "min_n")
    assert s["value"] == 0.9 and s["n"] == 150
    shuffle = stat(res, "3", "next_events_vs_relapse_shuffle")
    assert shuffle["registry_entry"]["max_value"] == mark(
        "next_events_vs_relapse_shuffle", "max_value"
    )
    assert shuffle["registry_entry"]["requires"] == ["3a"]


def test_marks_come_from_the_registry_not_the_script(monkeypatch: pytest.MonkeyPatch) -> None:
    low = arm_loh(agreement=0.5, kappa=0.4)
    assert outcome("0", **{"0": low}) == "fail"
    checks = [
        c.model_copy(update={"min_value": 0.1})
        if c.id.startswith("arm_loh_vs_absolute_") and c.counts_toward_status
        else c
        for c in REG.checks
    ]
    loose = REG.model_copy(update={"checks": checks})
    res = ev.decide_all(summaries(**{"0": low}), loose)
    assert res["groups"]["0"]["outcome"] == "pass"


def test_check_0_fail_and_not_enough_data() -> None:
    assert (
        outcome("0", **{"0": arm_loh(agreement=mark("arm_loh_vs_absolute_agreement") - 0.01)})
        == "fail"
    )
    assert outcome("0", **{"0": arm_loh(kappa=mark("arm_loh_vs_absolute_kappa") - 0.01)}) == "fail"
    few = arm_loh(agreement=0.5, n=mark("arm_loh_vs_absolute_agreement", "min_n") - 1)
    assert outcome("0", **{"0": few}) == "not_enough_data"  # too few: not a fail
    assert outcome("0", **{"0": arm_loh(agreement=0.85)}) == "pass"  # the mark itself passes


def test_check_1_floors_and_marks() -> None:
    assert outcome("1", **{"1": timing(agreement=0.5)}) == "fail"
    assert outcome("1", **{"1": timing(kappa=0.3)}) == "fail"
    assert outcome("1", **{"1": timing(n_events=99)}) == "not_enough_data"
    assert outcome("1", **{"1": timing(n_tumours=REG.check1_min_tumours - 1)}) == "not_enough_data"
    short = REG.check1_min_events_per_class - 1
    res = ev.decide_all(summaries(**{"1": timing(classes=(short, 140))}), REG)
    assert res["groups"]["1"]["outcome"] == "not_enough_data"
    assert any("class 'before'" in r for r in stat(res, "1", "timing_gain_kappa")["reasons"])
    short = timing(classes=(5, 140))  # a mutation-timing class below the floor: not judged
    short["check1"]["gain"]["kappa"] = None
    assert outcome("1", **{"1": short}) == "not_enough_data"


def test_check_1_kappa_undefined_has_its_own_outcome_and_wording() -> None:
    undefined = timing()
    undefined["check1"]["gain"]["kappa"] = None  # floors met, Onca put every gain in one class
    res = ev.decide_all(summaries(**{"1": undefined}), REG)
    g = res["groups"]["1"]
    assert g["outcome"] == "kappa_undefined"
    assert stat(res, "1", "timing_gain_agreement")["outcome"] == "pass"
    assert stat(res, "1", "timing_gain_kappa")["outcome"] == "kappa_undefined"
    assert "could not be told apart from chance" in g["user_text"]
    assert g["validated_suggestion"] is False
    statuses = {
        c["id"]: c["status"] for c in res["validation_status_entries"]["evolution.timing.gain"]
    }
    assert statuses == {"timing_gain_agreement": "passed", "timing_gain_kappa": "failed"}
    bad = timing(agreement=0.1)
    bad["check1"]["gain"]["kappa"] = None
    assert outcome("1", **{"1": bad}) == "fail"  # a real miss outranks an undefined kappa


def test_undefined_kappa_elsewhere_is_not_passed_and_not_called_too_few_tumours() -> None:
    other = arm_loh()
    other["all"]["kappa"] = None  # n is fine: kappa undefined because all one class
    res = ev.decide_all(summaries(**{"0": other}), REG)
    g = res["groups"]["0"]
    assert g["outcome"] == "kappa_undefined"
    k = stat(res, "0", "arm_loh_vs_absolute_kappa")
    assert k["outcome"] == "kappa_undefined"
    assert any("all one class" in r for r in k["reasons"])
    assert not any("too few" in r for r in k["reasons"])
    assert g["validated_suggestion"] is False
    entries = res["validation_status_entries"]["evolution.arm_loh"]
    by_id = {c["id"]: c for c in entries}
    assert by_id["arm_loh_vs_absolute_kappa"]["status"] == "failed"
    assert "all one class" in by_id["arm_loh_vs_absolute_kappa"]["statistic"]
    assert "no wording row" in g["evidence"]
    assert "too few" not in (g["user_text"] or "")
    # 3a: an undefined kappa also stops check 3 being interpreted
    bad = source()
    bad["gates"]["wgd"]["kappa"] = None
    assert outcome("3a", **{"3a": bad}) == "kappa_undefined"
    assert outcome("3", **{"3a": bad}) == "not_interpretable"


def test_non_finite_numbers_are_undefined_never_pass() -> None:
    nan, inf = float("nan"), float("inf")
    assert ev._num(nan) is None and ev._num(inf) is None and ev._num(-inf) is None
    assert outcome("0", **{"0": arm_loh(agreement=nan)}) != "pass"
    assert outcome("0", **{"0": arm_loh(kappa=nan)}) != "pass"
    assert outcome("1", **{"1": timing(agreement=nan)}) != "pass"
    assert outcome("2", **{"2": timing(before=(20, 18, nan))}) != "pass"
    assert outcome("3", **{"3": relapse(p=nan)}) != "pass"
    assert outcome("3a", **{"3a": source(max_share=nan)}) != "pass"


def test_check_2_needs_share_and_sign_test_for_both_tiers() -> None:
    assert outcome("2", **{"2": timing(before=(20, 12, 0.13))}) == "fail"  # share 0.6 < mark
    assert outcome("2", **{"2": timing(before=(20, 15, 0.2))}) == "fail"  # share ok, p not
    alpha = REG.check2_sign_test_alpha
    assert outcome("2", **{"2": timing(after=(20, 17, alpha))}) == "fail"  # p < alpha is strict
    assert outcome("2", **{"2": timing(after=(5, 5, 0.03))}) == "not_enough_data"
    assert outcome("2", **{"2": timing(before=(10, 9, 0.011))}) == "pass"


def test_check_3_p_is_strictly_below_the_mark_and_needs_enough_pairs() -> None:
    cap = mark("next_events_vs_relapse_shuffle", "max_value")
    floor = mark("next_events_vs_relapse_shuffle", "min_n")
    assert outcome("3", **{"3": relapse(p=cap - 0.001)}) == "pass"
    assert outcome("3", **{"3": relapse(p=cap)}) == "fail"
    assert outcome("3", **{"3": relapse(n=floor - 1, p=0.001)}) == "not_enough_data"
    assert outcome("3", **{"3": relapse(n=floor, p=0.001)}) == "pass"
    assert outcome("3", **{"3": relapse(evaluable=False)}) == "not_evaluable"


def test_check_3_is_not_interpretable_unless_3a_passes() -> None:
    bad_3a = source(wgd=(0.5, 0.2, 480))
    res = ev.decide_all(summaries(**{"3a": bad_3a, "3": relapse(p=0.001)}), REG)
    assert res["groups"]["3a"]["outcome"] == "fail"
    assert res["groups"]["3"]["outcome"] == "not_interpretable"
    assert "3a" in res["groups"]["3"]["reasons"][0]
    assert not res["groups"]["3"]["validated_suggestion"]
    # also when 3a could not be judged at all, or its summary is missing
    few = source(n_compared=50, wgd=(0.99, 0.99, 50))
    assert outcome("3", **{"3a": few}) == "not_interpretable"
    assert outcome("3", **{"3a": None}) == "not_interpretable"
    # 3a failing takes precedence over check 3 having too few pairs or being not evaluable
    assert outcome("3", **{"3a": bad_3a, "3": relapse(n=1)}) == "not_interpretable"
    assert outcome("3", **{"3a": bad_3a, "3": relapse(evaluable=False)}) == "not_interpretable"


def test_not_interpretable_group_records_every_statistic_as_not_checked() -> None:
    bad_3a = source(wgd=(0.5, 0.2, 480))
    res = ev.decide_all(summaries(**{"3a": bad_3a, "3": relapse(p=0.001)}), REG)
    entries = res["validation_status_entries"]["evolution.next_events"]
    assert entries
    for e in entries:
        assert e["status"] == "not checked"
        assert "requires 3a to pass" in e["statistic"]
    s = stat(res, "3", "next_events_vs_relapse_shuffle")
    assert s["outcome"] == "not_interpretable"
    assert s["judged_outcome"] == "pass"  # what it would have read, kept visible


def test_group_1_not_evaluable_does_not_borrow_the_cnloh_wording() -> None:
    # force a not_evaluable outcome through a counting entry without an extractor
    extra = EvolutionCheck(
        id="a_new_gate",
        statement="x",
        statistic="s",
        min_value=0.5,
        source="t",
        counts_toward_status=True,
        group="1",
        min_n=1,
    )
    reg = REG.model_copy(update={"checks": [*REG.checks, extra]})
    res = ev.decide_all(summaries(), reg)
    g = res["groups"]["1"]
    assert g["outcome"] == "not_evaluable"
    assert g["status_key"] == "evolution.timing.gain"
    assert g["wording_found"] is False
    assert "no wording row" in g["evidence"]
    assert "evolution.timing.cnloh" not in res["validation_status_entries"]
    ids = {c["id"] for c in res["validation_status_entries"]["evolution.timing.gain"]}
    assert "timing_gain_agreement" in ids and "a_new_gate" in ids
    assert [o["status_key"] for o in g["other_status_keys"]] == ["evolution.timing.cnloh"]


def test_check_3a_gates() -> None:
    assert outcome("3a", **{"3a": source(wgd=(0.8, 0.9, 480))}) == "fail"
    assert outcome("3a", **{"3a": source(wgd=(0.95, 0.5, 480))}) == "fail"
    assert outcome("3a", **{"3a": source(events=(0.7, 0.8, 220))}) == "fail"
    assert outcome("3a", **{"3a": source(events=(0.92, 0.5, 220))}) == "fail"
    cap = mark("source_concordance_one_sided_events", "max_value")
    assert outcome("3a", **{"3a": source(max_share=cap)}) == "pass"  # <= is the rule here
    assert outcome("3a", **{"3a": source(max_share=cap + 0.01)}) == "fail"
    floor = mark("source_concordance_min_tumours")
    assert outcome("3a", **{"3a": source(n_compared=floor - 1, wgd=(0.95, 0.9, floor - 1))}) == (
        "not_enough_data"
    )
    # event gates judged on tumours doubled on both sides, doubling gates on compared tumours
    res = ev.decide_all(summaries(**{"3a": source(events=(0.92, 0.8, floor - 1))}), REG)
    assert res["groups"]["3a"]["outcome"] == "not_enough_data"
    assert stat(res, "3a", "source_concordance_wgd_agreement")["outcome"] == "pass"
    assert stat(res, "3a", "source_concordance_event_agreement")["outcome"] == "not_enough_data"


def test_a_fail_beats_a_statistic_lacking_data() -> None:
    summary = source(wgd=(0.5, 0.2, 480), events=(0.92, 0.8, 10))
    assert outcome("3a", **{"3a": summary}) == "fail"


def test_missing_summary_is_not_enough_data() -> None:
    res = ev.decide_all(summaries(**{"0": None}), REG)
    assert res["groups"]["0"]["outcome"] == "not_enough_data"
    assert "summary file not found" in stat(res, "0", "arm_loh_vs_absolute_kappa")["reasons"]


def test_a_counting_entry_without_an_extractor_is_not_evaluable() -> None:
    extra = EvolutionCheck(
        id="a_new_gate",
        statement="x",
        statistic="s",
        min_value=0.5,
        source="t",
        counts_toward_status=True,
        group="0",
        min_n=1,
    )
    reg = REG.model_copy(update={"checks": [*REG.checks, extra]})
    res = ev.decide_all(summaries(), reg)
    assert res["groups"]["0"]["outcome"] == "not_evaluable"
    assert "no extractor" in stat(res, "0", "a_new_gate")["reasons"][0]


def test_wording_is_the_registrys_with_numbers_filled_in() -> None:
    res = ev.decide_all(summaries(**{"0": arm_loh(agreement=0.9123, kappa=0.7777, n=321)}), REG)
    g = res["groups"]["0"]
    assert g["status_key"] == "evolution.arm_loh"
    assert "0.91" in g["user_text"] and "0.78" in g["user_text"] and "321" in g["user_text"]
    assert "{" not in g["user_text"] and "{" not in g["evidence"]
    fail = ev.decide_all(summaries(**{"0": arm_loh(agreement=0.5)}), REG)["groups"]["0"]
    assert "not validated" in fail["user_text"]
    ni = ev.decide_all(summaries(**{"3a": source(wgd=(0.5, 0.1, 480))}), REG)["groups"]["3"]
    assert "could not be interpreted" in ni["user_text"] and "fail" in ni["evidence"]


def test_validation_status_entries_are_recorded_check_shaped() -> None:
    res = ev.decide_all(summaries(**{"0": arm_loh(kappa=0.1)}), REG, run_date="2026-11-22")
    entries = res["validation_status_entries"]
    assert set(entries) == {"evolution.arm_loh", "evolution.timing.gain", "evolution.next_events"}
    checks = [RecordedCheck.model_validate(c) for cs in entries.values() for c in cs]
    by_id = {c.id: c for c in checks}
    assert by_id["arm_loh_vs_absolute_agreement"].status == "passed"
    assert by_id["arm_loh_vs_absolute_kappa"].status == "failed"
    assert by_id["arm_loh_vs_absolute_kappa"].run_date == "2026-11-22"
    assert by_id["next_events_vs_relapse_shuffle"].n == 60
    assert "arm_loh_vs_absolute_doubling_agree_subset" not in by_id  # reported only: not recorded
    not_enough = ev.decide_all(summaries(**{"0": None}), REG)["validation_status_entries"]
    assert {c["status"] for c in not_enough["evolution.arm_loh"]} == {"not checked"}


def test_group_with_no_extra_status_key_still_lists_cnloh_wording() -> None:
    res = ev.decide_all(summaries(), REG)
    other = res["groups"]["1"]["other_status_keys"]
    assert [o["status_key"] for o in other] == ["evolution.timing.cnloh"]


def test_source_concordance_outcome_reads_the_summary_file(tmp_path: Path) -> None:
    f = tmp_path / "s.json"
    f.write_text(json.dumps(source()))
    assert ev.source_concordance_outcome(f) == "pass"
    f.write_text(json.dumps(source(max_share=0.5)))
    assert ev.source_concordance_outcome(f) == "fail"
    f.write_text(json.dumps({"n_compared": 0}))
    assert ev.source_concordance_outcome(f) == "not_enough_data"


def test_main_reads_summaries_and_writes_verdicts_json(tmp_path: Path) -> None:
    (tmp_path / "source_concordance").mkdir()
    (tmp_path / "arm_loh_summary.json").write_text(json.dumps(arm_loh()))
    (tmp_path / "timing_check_summary.json").write_text(json.dumps(timing()))
    (tmp_path / "relapse_next_events_summary.json").write_text(json.dumps(relapse()))
    sc_file = tmp_path / "source_concordance" / "source_concordance_summary.json"
    sc_file.write_text(json.dumps(source()))
    assert ev.main(["--dir", str(tmp_path)]) == 0
    out = json.loads((tmp_path / "evolution_verdicts.json").read_text())
    assert {g: d["outcome"] for g, d in out["groups"].items()} == {
        **dict.fromkeys(["0", "1", "2", "3", "3a"], "pass"),
        "1w": "not_run",  # no pcawg/timing_check_summary.json in the directory
    }
    assert out["registry"]["version"] == REG.version
    assert out["addendum"]["approval_commit"] == load_wgs_addendum().approval_commit
    assert out["rule_b"]["validated"] is False
    assert out["inputs"]["1w"]["sha256"] is None
    assert len(out["inputs"]["0"]["sha256"]) == 64
    (tmp_path / "pcawg").mkdir()
    (tmp_path / "pcawg" / "timing_check_summary.json").write_text(json.dumps(timing()))
    assert ev.main(["--dir", str(tmp_path), "--out", str(tmp_path / "with_1w.json")]) == 0
    with_1w = json.loads((tmp_path / "with_1w.json").read_text())
    assert with_1w["groups"]["1w"]["outcome"] == "pass" and with_1w["rule_b"]["validated"]
    (tmp_path / "pcawg" / "timing_check_summary.json").unlink()
    sc_file.unlink()
    assert ev.main(["--dir", str(tmp_path), "--out", str(tmp_path / "again.json")]) == 0
    again = json.loads((tmp_path / "again.json").read_text())
    assert again["groups"]["3a"]["outcome"] == "not_enough_data"
    assert again["groups"]["3"]["outcome"] == "not_interpretable"
    assert again["inputs"]["3a"]["sha256"] is None


# ------------------------------------------------------------------ check 1w and rule B (addendum)

ADD = load_wgs_addendum()
GROUP1_IDS = {"timing_gain_agreement", "timing_gain_kappa"}


def timing_with(wanted: str) -> dict[str, Any]:
    """A synthetic timing summary giving one outcome for check 1 or 1w."""
    if wanted == "pass":
        return timing()
    if wanted == "fail":
        return timing(agreement=0.5)
    if wanted == "not_enough_data":
        return timing(n_events=89)
    if wanted == "kappa_undefined":
        s = timing()
        s["check1"]["gain"]["kappa"] = None
        return s
    if wanted == "not_run":
        return {"not_run": "data gate stopped"}
    raise ValueError(wanted)


def decide_with_1w(**over: Any) -> dict[str, Any]:
    base = summaries(**{"1w": timing()})
    base.update(over)
    return ev.decide_all(base, REG, run_date="2026-12-03", addendum=ADD)


@pytest.mark.parametrize(
    "o1w,o1,valid",
    [
        ("pass", "not_enough_data", True),
        ("pass", "pass", True),
        ("pass", "fail", False),
        ("pass", "kappa_undefined", False),
        ("fail", "pass", False),
        ("not_enough_data", "pass", False),
        ("not_run", "pass", False),
    ],
)
def test_rule_b_matrix(o1w: str, o1: str, valid: bool) -> None:
    res = decide_with_1w(**{"1w": timing_with(o1w), "1": timing_with(o1)})
    assert res["groups"]["1w"]["outcome"] == o1w
    assert res["groups"]["1"]["outcome"] == o1
    rb = res["rule_b"]
    assert rb["status_key"] == "evolution.timing.gain"
    assert (rb["validated"], rb["outcome_1w"], rb["outcome_1"]) == (valid, o1w, o1)
    records = res["validation_status_entries"]["evolution.timing.gain"]
    group1 = [r for r in records if r["id"] in GROUP1_IDS]
    assert len(group1) == 2
    if valid:
        # the exception goes only on records that are "not checked"; a passed record needs none
        for r in group1:
            if r["status"] == "not checked":
                assert r["owner_exception"]
            else:
                assert r.get("owner_exception") is None
        assert rb["reason"] == "validated under rule B: 1w passed and check 1 did not fail"
        assert "{" not in rb["user_text"]
        assert "validated under a written owner exception" in rb["user_text"]
    else:
        assert all(r.get("owner_exception") is None for r in group1)
        assert rb["reason"].startswith("not validated under rule B")
        assert "not validated" in rb["user_text"]
    if o1w == "pass" and not valid:
        assert rb["user_text"] == ADD.rule_b["user_text_blocked_by_check1"]
    if o1w != "pass":
        assert rb["user_text"] == res["groups"]["1w"]["user_text"]
    # the key's evidence: 1w evidence | check 1 evidence | the rule-B sentence
    assert rb["evidence"] == " | ".join(
        [res["groups"]["1w"]["evidence"], res["groups"]["1"]["evidence"], rb["reason"]]
    )
    assert res["groups"]["1w"]["validated_suggestion"] is valid
    assert res["groups"]["1"]["validated_suggestion"] is valid


def test_owner_exception_only_on_not_checked_group1_records() -> None:
    res = decide_with_1w(**{"1w": timing_with("pass"), "1": timing_with("pass")})
    assert res["rule_b"]["validated"] is True
    group1 = [
        r
        for r in res["validation_status_entries"]["evolution.timing.gain"]
        if r["id"] in GROUP1_IDS
    ]
    assert {r["status"] for r in group1} == {"passed"}
    assert all(r.get("owner_exception") is None for r in group1)
    # a check-1 record that is "not checked" does get it
    res2 = decide_with_1w(**{"1w": timing_with("pass"), "1": timing_with("not_enough_data")})
    g1 = [
        r
        for r in res2["validation_status_entries"]["evolution.timing.gain"]
        if r["id"] in GROUP1_IDS
    ]
    assert {r["status"] for r in g1} == {"not checked"}
    assert all(r["owner_exception"] for r in g1)


def test_summary_not_run_field_gives_not_run() -> None:
    res = decide_with_1w(**{"1w": {"not_run": "sanity gate failed twice"}})
    g = res["groups"]["1w"]
    assert g["outcome"] == "not_run"
    assert "sanity gate failed twice" in g["reasons"]
    for s in g["statistics"]:
        assert s["outcome"] == "not_run" and s["reasons"] == ["sanity gate failed twice"]
    assert "NOT RUN" in g["evidence"] and "could not be run" in g["user_text"]
    statuses = {
        r["id"]: r["status"]
        for r in res["validation_status_entries"]["evolution.timing.gain"]
        if r["id"].startswith("wgs_")
    }
    assert statuses == dict.fromkeys(
        ["wgs_timing_gain_agreement", "wgs_timing_gain_kappa"], "not checked"
    )


@pytest.mark.parametrize("cohort", [None, "tcga"])
def test_1w_summary_from_another_cohort_is_not_run(cohort: str | None) -> None:
    s = timing()
    if cohort is None:
        del s["cohort"]
    else:
        s["cohort"] = cohort
    g = decide_with_1w(**{"1w": s})["groups"]["1w"]
    assert g["outcome"] == "not_run"
    for st in g["statistics"]:
        assert st["outcome"] == "not_run"
        assert st["reasons"] == ["1w summary is not from the PCAWG cohort"]


def test_missing_1w_summary_is_not_run_but_missing_group_1_stays_not_enough_data() -> None:
    res = decide_with_1w(**{"1w": None, "1": None})
    assert res["groups"]["1w"]["outcome"] == "not_run"
    assert res["groups"]["1"]["outcome"] == "not_enough_data"
    assert res["rule_b"]["validated"] is False
    # without the addendum nothing about check 1 changes
    plain = ev.decide_all(summaries(**{"1": None}), REG)
    assert "1w" not in plain["groups"] and "rule_b" not in plain
    assert plain["groups"]["1"]["outcome"] == "not_enough_data"


def test_rule_b_records_load(tmp_path: Path) -> None:
    res = decide_with_1w(
        **{
            "1w": timing(agreement=0.9123, kappa=0.7777, n_events=321),
            "1": timing_with("not_enough_data"),
        }
    )
    key = ADD.rule_b["status_key"]
    records = res["validation_status_entries"][key]

    def write(recs: list[dict[str, Any]]) -> Path:
        entry = FeatureStatus(
            validated=True,
            evidence=res["rule_b"]["evidence"],
            date="2026-12-03",
            checks=[RecordedCheck.model_validate(r) for r in recs],
        )
        path = tmp_path / "status.json"
        path.write_text(json.dumps({key: entry.model_dump()}))
        return path

    loaded = _load(write(records))[key]
    expected = ev._fill(ADD.rule_b["owner_exception"], res["groups"]["1w"]["values"])
    assert "0.91" in expected and "0.78" in expected and "321" in expected
    assert "{" not in expected
    assert {c.id for c in loaded.checks} == GROUP1_IDS | {
        "wgs_timing_gain_agreement",
        "wgs_timing_gain_kappa",
    }
    for c in loaded.checks:
        if c.id in GROUP1_IDS:
            assert c.status == "not checked"
            assert c.owner_exception == expected
            assert c.approval_commit == REG.approval_commit
        else:
            assert c.status == "passed"
            assert c.approval_commit == ADD.approval_commit
            assert c.owner_exception is None
    # without the exception the same records are refused
    stripped = [{**r, "owner_exception": None} for r in records]
    with pytest.raises(ValueError, match="not checked"):
        _load(write(stripped))


def test_frozen_registry_untouched() -> None:
    decide_with_1w()
    raw = json.loads(files("onca").joinpath("data", "evolution_checks.json").read_text())
    reg = load_evolution_registry()
    assert reg.checks == [EvolutionCheck.model_validate(c) for c in raw["checks"]]
    assert reg.check_outcomes == [CheckOutcomeText.model_validate(c) for c in raw["check_outcomes"]]
    assert all(c.group != "1w" for c in reg.checks)


def test_main_refuses_an_unapproved_addendum(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    unapproved = ADD.model_copy(update={"approval_commit": None})
    monkeypatch.setattr(ev, "load_wgs_addendum", lambda: unapproved)
    assert ev.main(["--dir", str(tmp_path)]) == 2
    assert "approval_commit" in capsys.readouterr().err
    assert not (tmp_path / "evolution_verdicts.json").exists()
