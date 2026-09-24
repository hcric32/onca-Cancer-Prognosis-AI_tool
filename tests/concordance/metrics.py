"""Concordance metrics for the published-concordance tests (spec §8)."""

from __future__ import annotations

from collections.abc import Hashable, Sequence
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


@dataclass
class SignatureConcordance:
    n_cases: int
    rhos: dict[str, float] = field(default_factory=dict)
    n_pairs: dict[str, int] = field(default_factory=dict)
    # Signatures constant on either side over the shared cases (Spearman is undefined).
    constant: list[str] = field(default_factory=list)
    # Constant in Onca's output although the published activities vary: always a failure.
    collapsed: list[str] = field(default_factory=list)
    ours_constant: list[str] = field(default_factory=list)
    published_constant: list[str] = field(default_factory=list)

    @property
    def median_rho(self) -> float:
        return float(np.median(list(self.rhos.values()))) if self.rhos else float("nan")

    def report_lines(self) -> list[str]:
        lines = []
        for sig in sorted(set(self.rhos) | set(self.constant), key=_signature_order):
            if sig in self.rhos:
                lines.append(f"{sig}: rho={self.rhos[sig]:.3f} (n={self.n_pairs[sig]})")
            else:
                in_ours, in_published = sig in self.ours_constant, sig in self.published_constant
                side = (
                    "both"
                    if in_ours and in_published
                    else ("Onca output only" if in_ours else "published data only")
                )
                lines.append(f"{sig}: constant — cannot correlate (constant in {side})")
        return lines


def _signature_order(sig: str) -> tuple[int, str]:
    digits = "".join(ch for ch in sig if ch.isdigit())
    return (int(digits) if digits else 0, sig)


def signature_concordance(ours: pd.DataFrame, published: pd.DataFrame) -> SignatureConcordance:
    """Per-signature Spearman rho between Onca's and published activities over shared cases.

    Signatures constant on either side are excluded from the median; a signature that is
    constant in Onca's output while the published values vary is recorded in `collapsed`.
    """
    shared = ours.index.intersection(published.index)
    result = SignatureConcordance(n_cases=len(shared))
    for sig in sorted(set(ours.columns) & set(published.columns), key=_signature_order):
        pair = pd.concat([ours.loc[shared, sig], published.loc[shared, sig]], axis=1).dropna()
        ours_constant = pair.iloc[:, 0].nunique() <= 1
        published_constant = pair.iloc[:, 1].nunique() <= 1
        if ours_constant or published_constant:
            result.constant.append(sig)
            if ours_constant:
                result.ours_constant.append(sig)
            if published_constant:
                result.published_constant.append(sig)
            if ours_constant and not published_constant:
                result.collapsed.append(sig)
            continue
        result.rhos[sig] = float(spearmanr(pair.iloc[:, 0], pair.iloc[:, 1]).statistic)
        result.n_pairs[sig] = len(pair)
    return result


def cohen_kappa(a: Sequence[Hashable], b: Sequence[Hashable]) -> float:
    """Cohen's kappa between two equal-length label sequences: (p_o - p_e) / (1 - p_e).

    Returns `nan` when the chance agreement p_e is 1 (both raters use a single, identical label).
    """
    if len(a) != len(b):
        raise ValueError(f"label sequences differ in length: {len(a)} vs {len(b)}")
    if len(a) == 0:
        return float("nan")
    n = len(a)
    p_o = sum(x == y for x, y in zip(a, b, strict=True)) / n
    labels = set(a) | set(b)
    count_a = {k: 0 for k in labels}
    count_b = {k: 0 for k in labels}
    for x in a:
        count_a[x] += 1
    for y in b:
        count_b[y] += 1
    p_e = sum(count_a[k] * count_b[k] for k in labels) / (n * n)
    if p_e == 1:
        return float("nan")
    return (p_o - p_e) / (1 - p_e)
