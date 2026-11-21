from __future__ import annotations

import json
import re
from importlib.resources import files

import pytest
from pydantic import ValidationError

from onca.evolution.registry import EvolutionCheck, EvolutionRegistry, load_evolution_registry


def test_check_optional_fields_default_so_old_entries_load() -> None:
    old = {
        "id": "x",
        "statement": "s",
        "statistic": "agreement",
        "min_value": None,
        "source": "src",
        "counts_toward_status": True,
    }
    c = EvolutionCheck.model_validate(old)
    assert (c.group, c.basis, c.max_value, c.min_n, c.requires) == ("", None, None, None, [])


def test_check_rejects_unknown_basis_and_fields() -> None:
    base = {
        "id": "x",
        "statement": "s",
        "statistic": "a",
        "min_value": 0.5,
        "source": "src",
        "counts_toward_status": True,
    }
    with pytest.raises(ValidationError):
        EvolutionCheck.model_validate({**base, "basis": "gut_feeling"})
    with pytest.raises(ValidationError):
        EvolutionCheck.model_validate({**base, "threshold": 0.5})


def test_registry_rejects_unknown_timing_column() -> None:
    raw = json.loads(files("onca").joinpath("data", "evolution_checks.json").read_text())
    raw["timing_gain_column_by_major"] = {"3": "time_3rd"}
    with pytest.raises(ValidationError):
        EvolutionRegistry.model_validate(raw)


def test_draft_registry_is_complete() -> None:
    reg = load_evolution_registry()
    ids = [c.id for c in reg.checks]
    assert len(ids) == len(set(ids))
    for c in reg.checks:
        assert c.group and c.basis is not None, c.id
        if c.basis == "onca_rule_of_thumb":
            assert c.reasoning, c.id  # every rule of thumb states its reasoning
        if c.counts_toward_status:
            assert c.min_value is not None or c.max_value is not None, c.id
            assert c.min_n is not None and c.on_fail, c.id
        else:
            assert c.basis == "reported_only", c.id
    groups = {c.group for c in reg.checks}
    assert all(g in groups for c in reg.checks for g in c.requires)


def test_source_concordance_marks_are_registered() -> None:
    marks = {c.id: c.min_value for c in load_evolution_registry().checks}
    for cid in (
        "source_concordance_wgd_agreement",
        "source_concordance_wgd_kappa",
        "source_concordance_event_agreement",
        "source_concordance_event_kappa",
        "source_concordance_min_tumours",
    ):
        assert marks.get(cid) is not None, cid


def test_check3_requires_source_concordance() -> None:
    shuffle = next(
        c for c in load_evolution_registry().checks if c.id == "next_events_vs_relapse_shuffle"
    )
    assert shuffle.requires == ["3a"] and shuffle.max_value == 0.05


def test_timing_mapping_draft() -> None:
    reg = load_evolution_registry()
    assert reg.timing_gain_column_by_major == {"3": "time_2nd", "4": "time"}
    assert reg.timing_min_clonal_snv_per_arm == 20
    assert reg.timing_min_reads_per_clonal_copy == 5.0


PLACEHOLDER = re.compile(r"\{(\w+)\}")
KNOWN_FIELDS = {
    "agreement", "kappa", "n_tumours", "n_arms", "n_events", "share_before", "share_after",
    "n_before", "n_after", "p_before", "p_after", "hit_rate", "null_mean", "p", "n_pairs",
    "source_outcome", "wgd_agreement", "wgd_kappa", "event_agreement", "event_kappa",
    "one_sided_max", "n_doubled_both",
}  # fmt: skip


def test_every_gated_group_has_worded_outcomes() -> None:
    reg = load_evolution_registry()
    have = {(o.group, o.outcome) for o in reg.check_outcomes}
    gated = {c.group for c in reg.checks if c.counts_toward_status}
    for g in gated:
        for outcome in ("pass", "fail", "not_enough_data"):
            assert (g, outcome) in have, (g, outcome)
    assert ("3", "not_interpretable") in have and ("3", "not_evaluable") in have
    assert len(have) == len(reg.check_outcomes)  # one wording per (group, outcome)


def test_outcome_wording_is_honest_and_fillable() -> None:
    reg = load_evolution_registry()
    for o in reg.check_outcomes:
        for text in (o.evidence, o.user_text):
            assert set(PLACEHOLDER.findall(text)) <= KNOWN_FIELDS, text
        if o.group in ("1", "2") and o.status_key != "evolution.timing.cnloh":
            assert "circular" in o.user_text and "circular" in o.evidence, o
        assert "docs/validation/evolution-checks.md" in o.user_text
    keys = {o.status_key for o in reg.check_outcomes} - {None}
    assert keys == {
        "evolution.arm_loh",
        "evolution.timing.gain",
        "evolution.timing.cnloh",
        "evolution.next_events",
    }
    three = [o for o in reg.check_outcomes if o.group == "3" and o.outcome != "pass"]
    assert all("exploratory" in o.user_text for o in three)


def test_stage_decisions_recorded() -> None:
    reg = load_evolution_registry()
    assert reg.min_doubled_per_cancer_type == 40
    assert reg.driver_amplifications == {}
    assert reg.source_concordance_sample_size == 500
    assert reg.timing_pooling_fallback == "snv_weighted"
    raw = json.loads(files("onca").joinpath("data", "evolution_checks.json").read_text())
    # read by timing_check.py (8921d86); real keys, not getattr fallbacks
    for key, value in (
        ("check1_min_tumours", 20),
        ("check1_min_events_per_class", 10),
        ("check2_sign_test_alpha", 0.05),
    ):
        assert raw[key] == value and getattr(reg, key) == value
    assert (reg.timing_wgd_time_method, reg.timing_arm_time_method) == (
        "pooled_2_2",
        "pooled_arm_state",
    )
