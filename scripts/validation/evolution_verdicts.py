"""Evolution-path verdicts: reads each check's summary JSON and the registry, decides.

Inputs (default ONCA_DATA_DIR/validation/...):
- check 0   arm_loh_summary.json                       (arm_loh_vs_absolute.py)
- checks 1+2 timing_check_summary.json                 (timing_check.py)
- check 3   relapse_next_events_summary.json           (relapse_next_events.py)
- check 3a  source_concordance/source_concordance_summary.json (source_concordance.py)
- check 1w  pcawg/timing_check_summary.json            (PCAWG whole genomes; addendum)

Check 1w lives in its own approved addendum (``evolution_checks_addendum_wgs.json``), merged in
at run time; the frozen registry file is never changed. ``main`` refuses to run while the
addendum has no ``approval_commit``. Rule B (addendum ``rule_b``) then decides
``evolution.timing.gain``: validated iff 1w passed and check 1 neither failed nor came out
kappa_undefined; when it validates, check 1's "not checked" records carry the filled
``owner_exception``.

For every registry check entry that counts toward status (``counts_toward_status``) it takes the
statistic out of the summary and compares it with the entry's ``min_value`` / ``max_value`` with
at least ``min_n`` of the entry's ``n_definition``. No pass mark lives here: marks, minimum
counts and the extra thresholds some checks use (check 1's tumour and per-class floors, check 2's
sign-test alpha) are read from the registry (``evolution_checks.json``). Each statistic's verdict
cites the registry entry id and the mark it was judged against.

Outcomes per statistic and per check group:
- ``pass``: every counting statistic meets its mark with enough data;
- ``fail``: at least one meets enough data and misses its mark;
- ``not_enough_data``: none failed, but a statistic lacks the data its entry needs (or its
  summary is missing);
- ``not_interpretable``: a group the check ``requires`` (check 3 requires 3a) did not pass;
- ``kappa_undefined``: check 1 only (registry outcome of that name): all data floors are met but
  kappa cannot be computed because Onca put every clearly timed gain in one class; not passed,
  recorded as failed, with its own wording;
- ``not_evaluable``: nothing to score (check 3 with no counted event; a counting registry entry
  this runner has no extractor for);
- ``not_run``: the summary says the check was not run (a truthy ``"not_run"`` reason: data gate
  stopped, sanity gate failed twice), or the summary is missing for a check whose
  ``missing_summary_outcome`` is ``not_run`` (check 1w). Recorded as not checked; under rule B it
  counts like not_enough_data.
Precedence for a group: not_interpretable, not_evaluable, not_run, fail, kappa_undefined,
not_enough_data, pass.

Output evolution_verdicts.json: per group the outcome, each statistic's verdict, the registry's
evidence and user text with the numbers filled in, and ``validation_status_entries`` (one
RecordedCheck-shaped dict per counting statistic, keyed by validation-status key) that Task 13
copies into validation_status.json.

Run as ``python -m scripts.validation.evolution_verdicts``.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import math
import sys
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from onca.config import data_dir
from onca.evolution.registry import (
    EvolutionCheck,
    EvolutionRegistry,
    WgsAddendum,
    load_evolution_registry,
    load_wgs_addendum,
    merged_registry,
)

OUTCOMES = (
    "pass",
    "fail",
    "not_enough_data",
    "not_interpretable",
    "not_evaluable",
    "kappa_undefined",
    "not_run",
)
PRECEDENCE = (
    "not_interpretable",
    "not_evaluable",
    "not_run",
    "fail",
    "kappa_undefined",
    "not_enough_data",
    "pass",
)
SOURCE_CONCORDANCE_GROUP = "3a"


@dataclass
class Reading:
    """One statistic as read from a summary: its value, n, and extra conditions.

    ``data_floors`` are (name, value, minimum) that must hold for the statistic to be judged at
    all (a miss is not_enough_data). ``mark_conditions`` are (name, value, op, bound) that must
    also hold for a pass (a miss is fail); op is one of >=, <=, <. ``strict_max`` makes the
    entry's ``max_value`` exclusive (p-values: p < mark; shares: share <= mark)."""

    value: float | None
    n: float | None
    data_floors: list[tuple[str, float | None, float]] = field(default_factory=list)
    mark_conditions: list[tuple[str, float | None, str, float]] = field(default_factory=list)
    strict_max: bool = False
    not_evaluable: str | None = None
    undefined_outcome: str = "not_enough_data"  # outcome when value is None with data floors met
    undefined_reason: str = "statistic undefined (data floors met)"


Extractor = Callable[[dict[str, Any], EvolutionRegistry], Reading]


def _get(d: Any, *keys: str) -> Any:
    for k in keys:
        if not isinstance(d, dict):
            return None
        d = d.get(k)
    return d


def _num(v: Any) -> float | None:
    if v is None:
        return None
    f = float(v)
    return f if math.isfinite(f) else None


_KAPPA_UNDEFINED = "kappa undefined: all one class"


def _undefined(stat: str) -> dict[str, str]:
    """How an undefined value reads: kappa is undefined when a side used a single class (not a
    data shortage), anything else undefined is judged as not enough data."""
    if stat == "kappa":
        return {"undefined_outcome": "kappa_undefined", "undefined_reason": _KAPPA_UNDEFINED}
    return {}


def _arm_loh(stat: str) -> Extractor:
    def read(s: dict[str, Any], reg: EvolutionRegistry) -> Reading:
        return Reading(
            _num(_get(s, "all", stat)), _num(_get(s, "all", "n_tumours")), **_undefined(stat)
        )

    return read


def _gain(stat: str) -> Extractor:
    def read(s: dict[str, Any], reg: EvolutionRegistry) -> Reading:
        g = _get(s, "check1", "gain") or {}
        floors: list[tuple[str, float | None, float]] = [
            ("tumours with clear gain events", _num(g.get("n_tumours")), reg.check1_min_tumours)
        ]
        classes = g.get("n_by_timing_class") or {}
        for label in ("before", "after"):
            floors.append(
                (
                    f"events in mutation-timing class '{label}'",
                    _num(classes.get(label)),
                    reg.check1_min_events_per_class,
                )
            )
        return Reading(
            _num(g.get(stat)),
            _num(g.get("n_events")),
            data_floors=floors,
            **_undefined(stat),
        )

    return read


def _tier(tier: str) -> Extractor:
    def read(s: dict[str, Any], reg: EvolutionRegistry) -> Reading:
        t = _get(s, "check2", "pooled", tier) or {}
        alpha = reg.check2_sign_test_alpha
        return Reading(
            _num(t.get("share")),
            _num(t.get("n_events")),
            mark_conditions=[("one-sided sign test p", _num(t.get("sign_test_p")), "<", alpha)],
        )

    return read


def _relapse_shuffle(s: dict[str, Any], reg: EvolutionRegistry) -> Reading:
    p = _get(s, "cross_patient_shuffle", "p_value")
    n = _get(s, "n_shuffle_informative")
    floor = next((c.min_n for c in reg.checks if c.id == "next_events_vs_relapse_shuffle"), None)
    enough = floor is not None and n is not None and n >= floor
    if s.get("evaluable") is False and enough:
        # too few pairs is judged first (below): then "no counted event" says nothing
        return Reading(None, _num(n), not_evaluable="no counted event in any recurrence")
    return Reading(_num(p), _num(n), strict_max=True)


def _wgd(stat: str) -> Extractor:
    def read(s: dict[str, Any], reg: EvolutionRegistry) -> Reading:
        return Reading(
            _num(_get(s, "gates", "wgd", stat)),
            _num(_get(s, "gates", "wgd", "n")),
            **_undefined(stat),
        )

    return read


def _events(stat: str) -> Extractor:
    def read(s: dict[str, Any], reg: EvolutionRegistry) -> Reading:
        return Reading(
            _num(_get(s, "gates", "events", stat)),
            _num(_get(s, "gates", "events", "n_doubled_both")),
            **_undefined(stat),
        )

    return read


def _one_sided(s: dict[str, Any], reg: EvolutionRegistry) -> Reading:
    return Reading(
        _num(_get(s, "gates", "events", "one_sided", "max_share")),
        _num(_get(s, "gates", "events", "n_doubled_both")),
    )


def _min_tumours(s: dict[str, Any], reg: EvolutionRegistry) -> Reading:
    n = _num(s.get("n_compared"))
    return Reading(n, n)


# registry check id -> how to read its statistic from the group's summary
EXTRACTORS: dict[str, Extractor] = {
    "arm_loh_vs_absolute_agreement": _arm_loh("agreement"),
    "arm_loh_vs_absolute_kappa": _arm_loh("kappa"),
    "timing_gain_agreement": _gain("agreement"),
    "timing_gain_kappa": _gain("kappa"),
    "tiers_before_majority": _tier("before"),
    "tiers_after_majority": _tier("after"),
    "next_events_vs_relapse_shuffle": _relapse_shuffle,
    "source_concordance_wgd_agreement": _wgd("agreement"),
    "source_concordance_wgd_kappa": _wgd("kappa"),
    "source_concordance_event_agreement": _events("agreement"),
    "source_concordance_event_kappa": _events("kappa"),
    "source_concordance_one_sided_events": _one_sided,
    "source_concordance_min_tumours": _min_tumours,
    # check 1w: same summary layout and floors as check 1 (PCAWG timing_check_summary.json)
    "wgs_timing_gain_agreement": _gain("agreement"),
    "wgs_timing_gain_kappa": _gain("kappa"),
}
# group -> the summary file it reads (relative to the validation directory)
SUMMARY_FILES = {
    "0": "arm_loh_summary.json",
    "1": "timing_check_summary.json",
    "2": "timing_check_summary.json",
    "3": "relapse_next_events_summary.json",
    "3a": "source_concordance/source_concordance_summary.json",
    "1w": "pcawg/timing_check_summary.json",
}


@dataclass
class StatVerdict:
    id: str
    group: str
    outcome: str
    value: float | None
    n: float | None
    registry: dict[str, Any]
    reasons: list[str]

    def as_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "group": self.group,
            "outcome": self.outcome,
            "value": self.value,
            "n": self.n,
            "registry_entry": self.registry,
            "reasons": self.reasons,
        }


def _registry_cite(c: EvolutionCheck) -> dict[str, Any]:
    return {
        "id": c.id,
        "min_value": c.min_value,
        "max_value": c.max_value,
        "min_n": c.min_n,
        "n_definition": c.n_definition,
        "basis": c.basis,
        "requires": list(c.requires),
    }


def judge_statistic(
    check: EvolutionCheck, summary: dict[str, Any] | None, reg: EvolutionRegistry
) -> StatVerdict:
    """pass / fail / not_enough_data / not_evaluable / not_run for one counting registry
    entry."""
    cite = _registry_cite(check)

    def done(outcome: str, r: Reading | None, reasons: list[str]) -> StatVerdict:
        return StatVerdict(
            check.id,
            check.group,
            outcome,
            None if r is None else r.value,
            None if r is None else r.n,
            cite,
            reasons,
        )

    extractor = EXTRACTORS.get(check.id)
    if extractor is None:
        return done("not_evaluable", None, [f"no extractor for registry entry {check.id}"])
    if summary is None:
        return done(check.missing_summary_outcome, None, ["summary file not found"])
    if summary.get("not_run"):
        return done("not_run", None, [str(summary["not_run"])])
    if check.group == "1w" and summary.get("cohort") != "pcawg":
        return done("not_run", None, ["1w summary is not from the PCAWG cohort"])
    r = extractor(summary, reg)
    if r.not_evaluable:
        return done("not_evaluable", r, [r.not_evaluable])
    reasons: list[str] = []
    if check.min_n is not None and (r.n is None or r.n < check.min_n):
        reasons.append(f"n {_fmt(r.n)} below the registry minimum {check.min_n}")
    for name, value, minimum in r.data_floors:
        if value is None or value < minimum:
            reasons.append(f"{name}: {_fmt(value)} below the registry minimum {minimum:g}")
    if reasons:
        return done("not_enough_data", r, reasons)
    if r.value is None:
        return done(r.undefined_outcome, r, [r.undefined_reason])
    assert r.value is not None
    misses: list[str] = []
    if check.min_value is not None and r.value < check.min_value:
        misses.append(f"{r.value:.3f} below the registry minimum {check.min_value:g}")
    if check.max_value is not None:
        over = r.value >= check.max_value if r.strict_max else r.value > check.max_value
        if over:
            op = "<" if r.strict_max else "<="
            misses.append(f"{r.value:.3f} not {op} the registry maximum {check.max_value:g}")
    for name, value, op, bound in r.mark_conditions:
        ok = value is not None and (
            value >= bound if op == ">=" else value <= bound if op == "<=" else value < bound
        )
        if not ok:
            misses.append(f"{name} {_fmt(value)} not {op} {bound:g}")
    return done("fail" if misses else "pass", r, misses)


def _fmt(v: Any, places: int = 2) -> str:
    if v is None:
        return "n/a"
    if isinstance(v, float) and not v.is_integer():
        return f"{v:.{places}f}"
    return str(int(v)) if isinstance(v, float | int) and not isinstance(v, bool) else str(v)


def combine(outcomes: Sequence[str]) -> str:
    """The group outcome from its statistics' outcomes (see PRECEDENCE)."""
    for o in PRECEDENCE:
        if o in outcomes:
            return o
    return "not_evaluable"  # a group with no counting statistics cannot be judged


def counting_checks(reg: EvolutionRegistry, group: str) -> list[EvolutionCheck]:
    return [c for c in reg.checks if c.group == group and c.counts_toward_status]


def groups_of(reg: EvolutionRegistry) -> list[str]:
    seen: list[str] = []
    for c in reg.checks:
        if c.counts_toward_status and c.group not in seen:
            seen.append(c.group)
    return seen


def decide_group(
    group: str,
    summaries: dict[str, dict[str, Any] | None],
    reg: EvolutionRegistry,
    _decided: dict[str, dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Outcome and statistic verdicts of one check group. ``summaries`` is keyed by group."""
    decided = _decided if _decided is not None else {}
    if group in decided:
        return decided[group]
    checks = counting_checks(reg, group)
    summary = summaries.get(group)
    stats = [judge_statistic(c, summary, reg) for c in checks]
    outcome = combine([s.outcome for s in stats])
    required = sorted({g for c in checks for g in c.requires})
    unmet = [g for g in required if decide_group(g, summaries, reg, decided)["outcome"] != "pass"]
    reasons: list[str] = []
    if outcome == "not_run":
        # why it was not run belongs in the verdict (the wording row has no reason placeholder)
        reasons = list(dict.fromkeys(r for s in stats if s.outcome == "not_run" for r in s.reasons))
    if unmet:
        outcome = "not_interpretable"
        reasons = [
            f"group {g} did not pass ({decide_group(g, summaries, reg, decided)['outcome']})"
            for g in unmet
        ]
    statistics = [s.as_dict() for s in stats]
    if unmet:
        # the group cannot be read, so no statistic in it may stand as passed or failed
        why = "requires " + ", ".join(unmet) + " to pass"
        for d in statistics:
            d["judged_outcome"] = d["outcome"]
            d["outcome"] = "not_interpretable"
            d["reasons"] = [why, *d["reasons"]]
    result = {
        "group": group,
        "outcome": outcome,
        "requires": required,
        "reasons": reasons,
        "statistics": statistics,
    }
    decided[group] = result
    return result


# ----------------------------------------------------------------------- wording and records


def _values(group: str, summary: dict[str, Any] | None, decided: dict[str, Any]) -> dict[str, Any]:
    s = summary or {}
    v: dict[str, Any] = {}
    if group == "0":
        a = s.get("all") or {}
        v = {
            "agreement": a.get("agreement"),
            "kappa": a.get("kappa"),
            "n_tumours": a.get("n_tumours"),
            "n_arms": a.get("n_arms"),
        }
    elif group in ("1", "1w"):  # 1w: same layout as check 1, from the PCAWG summary
        g = _get(s, "check1", "gain") or {}
        v = {
            "agreement": g.get("agreement"),
            "kappa": g.get("kappa"),
            "n_events": g.get("n_events"),
            "n_tumours": g.get("n_tumours"),
        }
    elif group == "2":
        for tier in ("before", "after"):
            t = _get(s, "check2", "pooled", tier) or {}
            v[f"share_{tier}"] = t.get("share")
            v[f"n_{tier}"] = t.get("n_events")
            v[f"p_{tier}"] = t.get("sign_test_p")
    elif group == "3":
        v = {
            "hit_rate": s.get("hit_rate"),
            "null_mean": _get(s, "cross_patient_shuffle", "null_mean"),
            "p": _get(s, "cross_patient_shuffle", "p_value"),
            "n_pairs": s.get("n_shuffle_informative"),
            "source_outcome": (decided.get(SOURCE_CONCORDANCE_GROUP) or {}).get("outcome"),
        }
    elif group == SOURCE_CONCORDANCE_GROUP:
        v = {
            "n_tumours": s.get("n_compared"),
            "n_doubled_both": _get(s, "gates", "events", "n_doubled_both"),
            "wgd_agreement": _get(s, "gates", "wgd", "agreement"),
            "wgd_kappa": _get(s, "gates", "wgd", "kappa"),
            "event_agreement": _get(s, "gates", "events", "agreement"),
            "event_kappa": _get(s, "gates", "events", "kappa"),
            "one_sided_max": _get(s, "gates", "events", "one_sided", "max_share"),
        }
    return v


class _Fill(dict[str, str]):
    def __missing__(self, key: str) -> str:
        return "n/a"


def _fill(template: str, values: dict[str, Any]) -> str:
    out = _Fill()
    for k, val in values.items():
        places = 3 if k.startswith("p") and not k.startswith("n_") else 2
        out[k] = _fmt(val, places) if not isinstance(val, str) else val
    return template.format_map(out)


def _expected(c: EvolutionCheck) -> str:
    parts = []
    if c.min_value is not None:
        parts.append(f">= {c.min_value:g}")
    if c.max_value is not None:
        parts.append(f"<= {c.max_value:g}")
    if c.min_n is not None:
        parts.append(f"n >= {c.min_n}")
    return f"{c.id}: " + ", ".join(parts)


def _record(
    c: EvolutionCheck, v: dict[str, Any], run_date: str, reg: EvolutionRegistry
) -> dict[str, Any]:
    """A RecordedCheck-shaped dict (onca.validation_status) for one counting statistic.
    not_run (like not_enough_data) is "not checked"; an addendum check cites its own
    approval commit."""
    status = {"pass": "passed", "fail": "failed", "kappa_undefined": "failed"}.get(
        v["outcome"], "not checked"
    )
    value, n = v["value"], v["n"]
    stat = f"{c.statistic}: {_fmt(value, 3)}"
    if v["reasons"]:
        stat += "; " + "; ".join(v["reasons"])
    return {
        "id": c.id,
        "kind": "independent_reference",
        "statement": c.statement,
        "status": status,
        "statistic": stat,
        "expected": _expected(c),
        "n": int(n) if n is not None else 0,
        "run_date": run_date,
        "source": "docs/validation/evolution-checks.md, evolution_verdicts.json",
        "counts_toward_status": c.counts_toward_status,
        "approval_commit": c.approval_commit or reg.approval_commit,
    }


def source_concordance_outcome(path: Path) -> str:
    """Check 3a's outcome from its summary JSON (the input check 3 takes)."""
    summary = json.loads(path.read_text(encoding="utf-8"))
    reg = load_evolution_registry()
    return str(
        decide_group(SOURCE_CONCORDANCE_GROUP, {SOURCE_CONCORDANCE_GROUP: summary}, reg)["outcome"]
    )


def apply_rule_b(result: dict[str, Any], add: WgsAddendum) -> dict[str, Any]:
    """Rule B (addendum ``rule_b``, Harry 2026-12-02): the status key is validated iff the
    deciding group (1w) passed and the must-not-fail group (1) is not in
    ``blocking_outcomes_of_1``. Adds ``result["rule_b"]``; when validated, every "not checked"
    record of the must-not-fail group under the key gets the owner exception filled with the
    deciding group's figures (a passed record needs none). The two groups'
    ``validated_suggestion`` follow rule B."""
    rb = add.rule_b
    key, decides, must = rb["status_key"], rb["decides"], rb["must_not_fail"]
    blocking = list(rb["blocking_outcomes_of_1"])
    g_dec, g_must = result["groups"][decides], result["groups"][must]
    o_dec, o_must = g_dec["outcome"], g_must["outcome"]
    validated = o_dec == "pass" and o_must not in blocking
    values = g_dec["values"]
    if validated:
        reason = f"validated under rule B: {decides} passed and check {must} did not fail"
        user_text = _fill(rb["user_text_validated"], values)
        exception = _fill(rb["owner_exception"], values)
        must_ids = {s["id"] for s in g_must["statistics"]}
        for rec in result["validation_status_entries"].get(key, []):
            if rec["id"] in must_ids and rec["status"] == "not checked":
                rec["owner_exception"] = exception
    elif o_dec == "pass":
        reason = (
            f"not validated under rule B: {decides} passed but check {must} is {o_must} "
            f"(rule B needs check {must} not {' or '.join(blocking)})"
        )
        user_text = rb["user_text_blocked_by_check1"]
    else:
        reason = f"not validated under rule B: check {decides} is {o_dec} (only a pass validates)"
        user_text = g_dec["user_text"]
    for g in (g_dec, g_must):
        g["validated_suggestion"] = validated
    evidence = " | ".join(str(e) for e in (g_dec["evidence"], g_must["evidence"], reason))
    result["rule_b"] = {
        "status_key": key,
        "validated": validated,
        "outcome_1w": o_dec,
        "outcome_1": o_must,
        "reason": reason,
        "evidence": evidence,
        "user_text": user_text,
        "decision_date": rb.get("decision_date"),
    }
    return result


def decide_all(
    summaries: dict[str, dict[str, Any] | None],
    reg: EvolutionRegistry | None = None,
    run_date: str | None = None,
    addendum: WgsAddendum | None = None,
) -> dict[str, Any]:
    """Every group's verdict. With ``addendum`` (check 1w) the addendum is merged into a copy of
    the registry first and rule B is applied to the result."""
    reg = reg or load_evolution_registry()
    if addendum is not None:
        reg = merged_registry(reg, addendum)
    run_date = run_date or datetime.date.today().isoformat()
    decided: dict[str, dict[str, Any]] = {}
    groups = groups_of(reg)
    for g in groups:
        decide_group(g, summaries, reg, decided)
    status_entries: dict[str, list[dict[str, Any]]] = {}
    out_groups: dict[str, Any] = {}
    for g in groups:
        d = dict(decided[g])
        values = _values(g, summaries.get(g), decided)
        rows = [c for c in reg.check_outcomes if c.group == g]
        # the group's own status key is the one its pass wording lives under; fixed wording on
        # other keys (e.g. check 1's copy-neutral LOH row) must never stand in for its outcome
        primary = next((c.status_key for c in rows if c.outcome == "pass"), None)
        main_text = next(
            (c for c in rows if c.outcome == d["outcome"] and c.status_key == primary), None
        )
        d["status_key"] = primary
        if main_text:
            d["evidence"] = _fill(main_text.evidence, values)
            d["user_text"] = _fill(main_text.user_text, values)
        else:
            d["evidence"] = (
                f"check {g} {d['outcome']}: no wording row in the registry for this outcome"
                if primary
                else None
            )
            d["user_text"] = None
        d["values"] = values
        d["wording_found"] = main_text is not None
        d["validated_suggestion"] = d["outcome"] == "pass" if d["status_key"] else None
        # fixed-wording entries on other status keys of the same group (display only)
        extras = [c for c in rows if c.outcome == "not_evaluable" and c.status_key != primary]
        d["other_status_keys"] = [
            {"status_key": c.status_key, "outcome": c.outcome, "evidence": c.evidence,
             "user_text": c.user_text}
            for c in extras
        ]  # fmt: skip
        if d["status_key"]:
            by_id = {c.id: c for c in counting_checks(reg, g)}
            status_entries.setdefault(d["status_key"], []).extend(
                _record(by_id[s["id"]], s, run_date, reg)
                for s in d["statistics"]
                if s["id"] in by_id
            )
        out_groups[g] = d
    result: dict[str, Any] = {
        "run_date": run_date,
        "registry": {"version": reg.version, "approval_commit": reg.approval_commit},
        "precedence": list(PRECEDENCE),
        "groups": out_groups,
        "validation_status_entries": status_entries,
        "note": (
            "validation_status_entries are RecordedCheck-shaped (onca.validation_status); copy "
            "them into the status key's checks in Task 13. kind is 'independent_reference' for "
            "every check: CheckKind has no value for relapse or timing checks yet."
        ),
    }
    if addendum is not None:
        result["addendum"] = {
            "version": addendum.version,
            "approval_commit": addendum.approval_commit,
        }
        apply_rule_b(result, addendum)
    return result


def _load(path: Path) -> dict[str, Any] | None:
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else None


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    base = data_dir() / "validation"
    ap.add_argument("--dir", type=Path, default=base, help="directory holding the summaries")
    for group, name in SUMMARY_FILES.items():
        ap.add_argument(f"--summary-{group}", type=Path, default=None, help=f"default: {name}")
    ap.add_argument("--out", type=Path, default=None, help="default: <dir>/evolution_verdicts.json")
    args = ap.parse_args(argv)
    addendum = load_wgs_addendum()
    if addendum.approval_commit is None:
        print(
            "refusing to run: the check 1w addendum (evolution_checks_addendum_wgs.json) has no "
            "approval_commit; it must be approved before any verdict is written",
            file=sys.stderr,
        )
        return 2
    paths = {
        g: getattr(args, f"summary_{g}") or args.dir / name for g, name in SUMMARY_FILES.items()
    }
    summaries = {g: _load(p) for g, p in paths.items()}
    result = decide_all(summaries, addendum=addendum)
    result["inputs"] = {
        g: {
            "path": str(p),
            "sha256": hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else None,
        }
        for g, p in paths.items()
    }
    out = args.out or args.dir / "evolution_verdicts.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for g, d in result["groups"].items():
        print(f"check {g}: {d['outcome']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
