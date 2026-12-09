"""The pre-registered check S1 (docs/validation/subclonal-checks.md), read from packaged data."""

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


def load_s1() -> S1Spec:
    text = files("onca").joinpath("data", "subclonal_checks.json").read_text(encoding="utf-8")
    return S1Spec.model_validate(json.loads(text))
