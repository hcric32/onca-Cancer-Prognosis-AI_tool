"""Check 1w registry addendum (PCAWG whole-genome gain timing): its marks must equal check 1's,
and the frozen registry file must stay byte-identical to main."""

from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
from importlib.resources import files
from pathlib import Path

import pytest

from onca.evolution.registry import (
    CheckOutcomeText,
    EvolutionCheck,
    load_evolution_registry,
    load_wgs_addendum,
    merged_registry,
)

# sha256 of src/onca/data/evolution_checks.json on main (registry approval 7bd4ee3), 2026-12-02.
FROZEN_SHA256 = "6f8b0332476d8832787a819e211bf4f1ee93c0df9269585bf7282fc17cff0851"
REPO = Path(__file__).resolve().parents[1]


def _addendum() -> dict:
    text = files("onca").joinpath("data", "evolution_checks_addendum_wgs.json").read_text()
    return json.loads(text)


def test_addendum_marks_equal_check1() -> None:
    add = _addendum()
    frozen = {c.id: c for c in load_evolution_registry().checks}
    wgs = {c["id"]: EvolutionCheck.model_validate(c) for c in add["checks"]}
    for new_id, old_id in (
        ("wgs_timing_gain_agreement", "timing_gain_agreement"),
        ("wgs_timing_gain_kappa", "timing_gain_kappa"),
    ):
        new, old = wgs[new_id], frozen[old_id]
        assert new.group == "1w" and new.counts_toward_status
        assert new.min_value == old.min_value
        assert (new.max_value, new.min_n) == (old.max_value, old.min_n)
        assert new.n_definition in (old.n_definition, "as for wgs_timing_gain_agreement")
    assert {c.id for c in wgs.values() if c.counts_toward_status} == {
        "wgs_timing_gain_agreement",
        "wgs_timing_gain_kappa",
    }
    reg = load_evolution_registry()
    assert (reg.check1_min_tumours, reg.check1_min_events_per_class) == (20, 10)

    # One wording row per 1w outcome, all on the gain key, each with the circular caveat.
    rows = add["check_outcomes"]
    assert sorted(r["outcome"] for r in rows) == sorted(
        ["pass", "fail", "not_enough_data", "kappa_undefined", "not_run"]
    )
    for r in rows:
        CheckOutcomeText.model_validate(r)
        assert r["group"] == "1w" and r["status_key"] == "evolution.timing.gain"
        assert "Partly circular" in r["evidence"] and "Partly circular" in r["user_text"]
    assert add["approval_commit"] is None or isinstance(add["approval_commit"], str)
    assert add["rule_b"]["decides"] == "1w" and add["rule_b"]["must_not_fail"] == "1"

    # The frozen registry file is unchanged from main.
    frozen_path = REPO / "src" / "onca" / "data" / "evolution_checks.json"
    data = frozen_path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == FROZEN_SHA256
    if shutil.which("git") is None:
        pytest.skip("git not available for the main-branch comparison")
    main = subprocess.run(
        ["git", "show", "main:src/onca/data/evolution_checks.json"],
        cwd=REPO,
        capture_output=True,
        check=False,
    )
    if main.returncode != 0:
        pytest.skip("main branch not available for the comparison")
    assert hashlib.sha256(main.stdout).hexdigest() == hashlib.sha256(data).hexdigest()


def test_load_wgs_addendum_stamps_checks_and_keeps_every_key() -> None:
    raw = _addendum()
    add = load_wgs_addendum()
    assert add.approval_commit == raw["approval_commit"] == "5818048"
    assert add.version == raw["version"]
    assert [c.id for c in add.checks] == [c["id"] for c in raw["checks"]]
    for c in add.checks:
        assert c.approval_commit == add.approval_commit
        assert c.missing_summary_outcome == "not_run"
    assert len(add.check_outcomes) == len(raw["check_outcomes"])
    # the blocks with free-form keys come through whole
    assert add.rule_b == raw["rule_b"]
    assert add.sanity_gate == raw["sanity_gate"]
    assert add.gritic == raw["gritic"]
    # the frozen registry's checks keep the defaults
    for c in load_evolution_registry().checks:
        assert c.approval_commit is None and c.missing_summary_outcome == "not_enough_data"


def test_merged_registry_appends_without_touching_the_frozen_one() -> None:
    reg, add = load_evolution_registry(), load_wgs_addendum()
    before = (list(reg.checks), list(reg.check_outcomes))
    merged = merged_registry(reg, add)
    assert merged.checks == [*reg.checks, *add.checks]
    assert merged.check_outcomes == [*reg.check_outcomes, *add.check_outcomes]
    assert merged.approval_commit == reg.approval_commit
    assert (reg.checks, reg.check_outcomes) == before
