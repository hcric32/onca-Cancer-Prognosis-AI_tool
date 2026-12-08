"""TCGA per-cancer-type comparison panel: packaged distributions and percentile ranges."""

from __future__ import annotations

import json
import math
from bisect import bisect_left, bisect_right
from collections.abc import Sequence
from functools import cache
from importlib.resources import files
from itertools import pairwise

from pydantic import BaseModel, ConfigDict, model_validator

Z95 = 1.959964

MEASURES: tuple[str, ...] = (
    "ploidy.fraction_genome_altered",
    "wgii.wgii",
    "aneuploidy.score",
    "loh.loh_fraction",
    "regions.amplification_count",
)

MEASURE_NAMES: dict[str, str] = {
    "ploidy.fraction_genome_altered": "Fraction of genome altered",
    "wgii.wgii": "wGII",
    "aneuploidy.score": "Aneuploidy score (arms altered)",
    "loh.loh_fraction": "LOH fraction",
    "regions.amplification_count": "Amplification regions",
}

# Measure -> key in the validation status file (CIN signatures map to "cin_signatures").
MEASURE_STATUS_KEY: dict[str, str] = {
    "ploidy.fraction_genome_altered": "ploidy.fraction_genome_altered",
    "wgii.wgii": "wgii.wgii",
    "aneuploidy.score": "aneuploidy.score",
    "loh.loh_fraction": "loh.loh_fraction",
    "regions.amplification_count": "gene_cn.regions.amplification",
}


class ArmCounts(BaseModel):
    model_config = ConfigDict(extra="forbid")

    gain: int
    loss: int
    n: int


class TypeDistribution(BaseModel):
    model_config = ConfigDict(extra="forbid")

    n: int
    measures: dict[str, list[float]]  # each list sorted ascending
    doubled_k: int
    doubled_n: int
    arms: dict[str, ArmCounts]


class PanelFile(BaseModel):
    model_config = ConfigDict(extra="forbid")

    version: str
    built_from: str
    onca_version: str
    approval_commit: str | None
    types: dict[str, TypeDistribution]

    @model_validator(mode="after")
    def _measures_sorted(self) -> PanelFile:
        for cancer_type, dist in self.types.items():
            for measure, values in dist.measures.items():
                if any(a > b for a, b in pairwise(values)):
                    raise ValueError(f"type panel: {cancer_type} {measure} is not sorted")
        return self


def _read_packaged() -> str:
    return files("onca").joinpath("data", "type_panel.json").read_text()


@cache
def load_type_panel() -> PanelFile:
    return PanelFile.model_validate(json.loads(_read_packaged()))


def _wilson(k: float, n: int) -> tuple[float, float]:
    """Wilson interval on k/n, k possibly fractional; both ends as proportions."""
    p = k / n
    d = 1 + Z95 * Z95 / n
    centre = (p + Z95 * Z95 / (2 * n)) / d
    half = Z95 * math.sqrt(p * (1 - p) / n + Z95 * Z95 / (4 * n * n)) / d
    # Float noise can put a bound a hair on the wrong side of p at k == 0 or k == n.
    return max(0.0, min(p, centre - half)), min(1.0, max(p, centre + half))


def percentile_with_range(values: Sequence[float], x: float) -> tuple[float, float, float] | None:
    """(mid-rank percentile, Wilson 95% low, high), all 0-100; values must be sorted.

    None for no values or a zero-variance distribution (whose percentiles are artefacts)."""
    n = len(values)
    if n == 0 or values[0] == values[-1]:
        return None
    below = bisect_left(values, x)
    ties = bisect_right(values, x) - below
    k = below + 0.5 * ties
    lo, hi = _wilson(k, n)
    return 100.0 * k / n, 100.0 * lo, 100.0 * hi


def share_with_range(k: int, n: int) -> tuple[float, float, float]:
    """(share, Wilson 95% low, high) of k in n, all 0-100."""
    lo, hi = _wilson(k, n)
    return 100.0 * k / n, 100.0 * lo, 100.0 * hi


def arm_state(weighted_cn: float | None, baseline: int) -> int | None:
    """+1 gain, -1 loss, 0 neutral against `baseline` copies; None when no copy number."""
    if weighted_cn is None:
        return None
    diff = weighted_cn - baseline
    if diff >= 0.5:
        return 1
    if diff <= -0.5:
        return -1
    return 0
