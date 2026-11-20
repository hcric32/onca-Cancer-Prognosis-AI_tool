"""A small LUAD path patched in, because the shipped paths file is built from TCGA later."""

from __future__ import annotations

import pytest

from onca.evolution import display as display_mod
from onca.evolution import reading as reading_mod
from onca.evolution.paths import CancerTypePath, EvolutionPaths, TierEvent


def patch_luad_path(monkeypatch: pytest.MonkeyPatch) -> None:
    def tier(event_id: str, kind: str, which: str) -> TierEvent:
        return TierEvent.model_validate(
            {
                "event_id": event_id,
                "kind": kind,
                "tier": which,
                "fraction_in_tier": 0.5,
                "ci_low": 0.3,
                "ci_high": 0.7,
                "prevalence": 0.4,
                "n_with_event": 20,
            }
        )

    path = CancerTypePath(
        cancer_type="LUAD",
        n_doubled=50,
        n_total=100,
        events=[tier("17p_loss", "loss", "before"), tier("8q_gain", "gain", "after")],
    )
    base = reading_mod.load_evolution_paths()
    patched = EvolutionPaths(
        version=base.version,
        approval_commit=base.approval_commit,
        built_from=base.built_from,
        onca_version=base.onca_version,
        paths={"LUAD": path},
    )
    monkeypatch.setattr(reading_mod, "load_evolution_paths", lambda: patched)
    monkeypatch.setattr(display_mod, "load_evolution_paths", lambda: patched)
