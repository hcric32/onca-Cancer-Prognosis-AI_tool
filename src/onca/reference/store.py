"""Reference distributions and percentile comparison (spec §6.4)."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
from pydantic import BaseModel

from onca.results import AnalysisResults, ReferenceComparison
from onca.tools.base import ToolStatus

SMALL_COHORT = 30
PANCAN = "PANCAN"


class ReferenceManifest(BaseModel):
    cohort: str
    version: str
    onca_version: str
    built_at: str
    sources: dict[str, str]
    n_cases: int


class ReferenceStore:
    def __init__(self, values: pd.DataFrame, manifest: ReferenceManifest) -> None:
        self.values = values
        self.manifest = manifest

    @classmethod
    def load(cls, directory: Path) -> ReferenceStore:
        manifest = ReferenceManifest.model_validate_json((directory / "manifest.json").read_text())
        return cls(pd.read_parquet(directory / "values.parquet"), manifest)

    def percentile(
        self, feature: str, value: float, cancer_type: str
    ) -> ReferenceComparison | None:
        rows = self.values[self.values["feature"] == feature]
        if cancer_type != PANCAN:
            rows = rows[rows["cancer_type"] == cancer_type]
        if rows.empty:
            return None
        v = rows["value"].to_numpy(dtype=float)
        n = len(v)
        pct = 100.0 * (float((v < value).sum()) + 0.5 * float((v == value).sum())) / n
        return ReferenceComparison(
            feature=feature,
            value=value,
            cohort=self.manifest.cohort,
            cohort_version=self.manifest.version,
            cancer_type=cancer_type,
            percentile=round(pct, 1),
            cohort_size=n,
            small_cohort=n < SMALL_COHORT,
        )


def comparable_features(results: AnalysisResults) -> dict[str, float]:
    out: dict[str, float] = {}
    tr = results.tool_results
    if (p := tr.get("ploidy")) and p.status is ToolStatus.OK:
        out["ploidy.ploidy"] = float(p.data["ploidy"])
        out["ploidy.fraction_genome_altered"] = float(p.data["fraction_genome_altered"])
    if (w := tr.get("wgd")) and w.status is ToolStatus.OK:
        out["wgd.fraction_major_cn_ge_2"] = float(w.data["fraction_major_cn_ge_2"])
    if (c := tr.get("cin_signatures")) and c.status is ToolStatus.OK:
        for sig, val in sorted(c.data["activities"].items()):
            out[f"cin_signatures.{sig}"] = float(val)
    return out


def compare_results(results: AnalysisResults, store: ReferenceStore) -> list[ReferenceComparison]:
    cohorts = [results.cancer_type, PANCAN] if results.cancer_type else [PANCAN]
    comps: list[ReferenceComparison] = []
    for feature, value in comparable_features(results).items():
        for cohort in cohorts:
            if cohort and (c := store.percentile(feature, value, cohort)):
                comps.append(c)
    return comps
