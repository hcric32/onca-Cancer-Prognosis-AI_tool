"""The pre-registered checks S1 and S2 (docs/validation/subclonal-checks.md), from packaged data."""

from __future__ import annotations

import json
from importlib.resources import files

from pydantic import BaseModel


class S1Spec(BaseModel):
    s1a_max: float
    s1b_min: float
    s1c_within: float
    s1c_share: float
    s1d_max: float
    s1e_min: float
    min_clonal_sims: int
    min_subclone_sims: int
    snv_grid: list[int]
    nrpcc_grid: list[int]
    share_options: list[float]
    draws: int
    seed: int
    approval_commit: str | None


class S2Spec(BaseModel):
    """Check S2, presence only. Grids, draws, seed and split are S1's, unchanged."""

    s2a_max: float
    s2a_wilson_upper_max: float
    s2a_wilson_z: float
    s2b_min: float
    s2d_max: float
    s2e_min: float
    min_clonal_sims: int
    min_subclone_sims: int
    approval_commit: str | None


def _checks() -> dict[str, object]:
    text = files("onca").joinpath("data", "subclonal_checks.json").read_text(encoding="utf-8")
    data: dict[str, object] = json.loads(text)
    return data


def load_s1() -> S1Spec:
    return S1Spec.model_validate(_checks())


def load_s2() -> S2Spec:
    return S2Spec.model_validate(_checks()["s2"])
