"""A small LUAD path patched in, because the shipped paths file is built from TCGA later."""

from __future__ import annotations

import pytest

from onca.evolution import reading as reading_mod
from onca.evolution.paths import CancerTypePath, EvolutionPaths, TierEvent, wilson


def patch_luad_path(monkeypatch: pytest.MonkeyPatch) -> None:
    def tier(event_id: str, kind: str, which: str) -> TierEvent:
        # Real timed counts, so departures can recover them; "after" is clearly after.
        k = 16 if which == "after" else 10
        low, high = wilson(k, 20)
        return TierEvent.model_validate(
            {
                "event_id": event_id,
                "kind": kind,
                "tier": which,
                "fraction_in_tier": k / 20,
                "ci_low": low,
                "ci_high": high,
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
