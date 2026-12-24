"""Reference distributions and percentile comparison (spec §6.4)."""

from __future__ import annotations

import difflib
from collections.abc import Iterable
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from onca import validation_status
from onca.errors import ReferenceDataError
from onca.reference.manifest import ReferenceManifest
from onca.results import AnalysisResults, ReferenceComparison
from onca.tools.base import ToolStatus

SMALL_COHORT = 30
PANCAN = "PANCAN"

# Reference features a user's result can be compared against (see comparable_features()).
# Everything else in values.parquet (per-gene and per-arm calls, ascat.* passthrough columns,
# segment-weighted ploidy, the binary WGD call) is used only by the validation tests, so
# ReferenceStore.load skips it unless asked: ~6M of the ~6.5M reference rows.
COMPARABLE_SCALARS = (
    "ploidy.ploidy",
    "ploidy.fraction_genome_altered",
    "wgd.fraction_major_cn_ge_2",
    "aneuploidy.score",
    "wgii.wgii",
    "loh.loh_fraction",
    "loh.homdel_fraction",
)
COMPARABLE_PREFIXES = ("cin_signatures.",)


def is_comparable_feature(feature: str) -> bool:
    return feature in COMPARABLE_SCALARS or feature.startswith(COMPARABLE_PREFIXES)


# Plain-language names users commonly type instead of a TCGA study code.
CANCER_TYPE_ALIASES: dict[str, str] = {
    "breast": "BRCA",
    "prostate": "PRAD",
    "ovarian": "OV",
    "lung adenocarcinoma": "LUAD",
    "lung squamous": "LUSC",
    "colorectal": "COAD",
    "glioblastoma": "GBM",
    "pancreatic": "PAAD",
    "melanoma": "SKCM",
    "kidney clear cell": "KIRC",
}
_FILLER_WORDS = frozenset({"cancer", "carcinoma", "tumour", "tumor"})


def suggest_cancer_type(raw: str, codes: Iterable[str]) -> str | None:
    """Best guess at the reference code the user meant, or None."""
    valid = sorted(set(codes))
    upper = raw.strip().upper()
    if upper in valid:
        return upper
    words = raw.lower().replace("_", " ").replace("-", " ").split()
    key = " ".join(w for w in words if w not in _FILLER_WORDS)
    alias = CANCER_TYPE_ALIASES.get(key)
    if alias is None:
        close = difflib.get_close_matches(key, list(CANCER_TYPE_ALIASES), n=1, cutoff=0.8)
        alias = CANCER_TYPE_ALIASES[close[0]] if close else None
    if alias is not None and alias in valid:
        return alias
    matches = difflib.get_close_matches(upper, valid, n=1, cutoff=0.6)
    return matches[0] if matches else None


def unknown_cancer_type_warning(raw: str, store: ReferenceStore) -> str:
    codes = store.cancer_types()
    suggestion = suggest_cancer_type(raw, codes)
    hint = f" — did you mean {suggestion}?" if suggestion else "."
    return (
        f"Cancer type {raw.strip().upper()!r} is not in the reference cohort{hint} "
        f"Valid codes: {', '.join(codes)}. Continuing with the pan-cancer comparison only."
    )


class ReferenceStore:
    def __init__(self, values: pd.DataFrame, manifest: ReferenceManifest) -> None:
        self.values = values
        self.manifest = manifest

    @classmethod
    def load(cls, directory: Path, all_features: bool = False) -> ReferenceStore:
        """Load a built reference. Only comparable features are read (a parquet filter)
        unless `all_features` is set, as the validation tests need.

        Raises ReferenceDataError when a file is missing or cannot be read."""
        try:
            return cls._load(directory, all_features)
        except (OSError, ValueError, pa.ArrowException) as exc:
            raise ReferenceDataError(
                f"The reference cohort in {directory} cannot be read ({type(exc).__name__}); a "
                "file may be damaged or incomplete. Rebuild it with `onca reference build`."
            ) from exc

    @classmethod
    def _load(cls, directory: Path, all_features: bool) -> ReferenceStore:
        manifest = ReferenceManifest.model_validate_json((directory / "manifest.json").read_text())
        values = directory / "values.parquet"
        if not values.exists():
            raise ReferenceDataError(
                f"The reference cohort in {directory} is incomplete: manifest.json is present "
                "but values.parquet is missing. Rebuild it with `onca reference build`."
            )
        if all_features:
            return cls(pd.read_parquet(values), manifest)
        feature = pc.field("feature")
        wanted = feature.isin(list(COMPARABLE_SCALARS))
        for prefix in COMPARABLE_PREFIXES:
            wanted = wanted | pc.starts_with(feature, prefix)
        table = pq.read_table(values, filters=wanted)
        return cls(table.to_pandas().reset_index(drop=True), manifest)

    def cancer_types(self) -> list[str]:
        """Cancer type codes present in the reference (sorted)."""
        return sorted(str(c) for c in self.values["cancer_type"].unique())

    def has_cancer_type(self, cancer_type: str) -> bool:
        return cancer_type == PANCAN or cancer_type in self.cancer_types()

    def percentile(
        self, feature: str, value: float, cancer_type: str, source_result_id: str
    ) -> ReferenceComparison | None:
        """Mid-rank percentile of `value` in the cohort, or None when there is nothing to
        compare against: no reference values, or a zero-variance distribution (e.g. a
        signature that is 0 for every reference case), whose percentiles are artefacts."""
        rows = self.values[self.values["feature"] == feature]
        if cancer_type != PANCAN:
            rows = rows[rows["cancer_type"] == cancer_type]
        if rows.empty:
            return None
        v = rows["value"].to_numpy(dtype=float)
        if float(v.max()) == float(v.min()):
            return None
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
            validated=validation_status.feature_validated(feature),
            caveat=validation_status.feature_caveat(feature),
            source_result_id=source_result_id,
        )


def load_default_reference(ref_dir: Path) -> ReferenceStore | None:
    """The reference built in `ref_dir`, or None when none has been built there.

    Raises ReferenceDataError when a manifest is present but the reference cannot be read.
    """
    if not (ref_dir / "manifest.json").exists():
        return None
    return ReferenceStore.load(ref_dir)


def comparable_features(results: AnalysisResults) -> dict[str, tuple[float, str]]:
    """Feature name -> (value, result_id of the tool result it came from)."""
    out: dict[str, tuple[float, str]] = {}
    tr = results.tool_results
    custom = {n for n, r in tr.items() if r.provenance.params}
    if (p := tr.get("ploidy")) and "ploidy" not in custom and p.status is ToolStatus.OK:
        out["ploidy.ploidy"] = (float(p.data["ploidy"]), p.result_id)
        out["ploidy.fraction_genome_altered"] = (
            float(p.data["fraction_genome_altered"]),
            p.result_id,
        )
    if (w := tr.get("wgd")) and "wgd" not in custom and w.status is ToolStatus.OK:
        out["wgd.fraction_major_cn_ge_2"] = (float(w.data["fraction_major_cn_ge_2"]), w.result_id)
    if (a := tr.get("aneuploidy")) and "aneuploidy" not in custom and a.status is ToolStatus.OK:
        out["aneuploidy.score"] = (float(a.data["score"]), a.result_id)
    if (wg := tr.get("wgii")) and "wgii" not in custom and wg.status is ToolStatus.OK:
        out["wgii.wgii"] = (float(wg.data["wgii"]), wg.result_id)
    if (loh := tr.get("loh")) and "loh" not in custom and loh.status is ToolStatus.OK:
        out["loh.loh_fraction"] = (float(loh.data["loh_fraction"]), loh.result_id)
        out["loh.homdel_fraction"] = (float(loh.data["homdel_fraction"]), loh.result_id)
    if (
        (c := tr.get("cin_signatures"))
        and "cin_signatures" not in custom
        and c.status is ToolStatus.OK
    ):
        for sig, val in sorted(c.data["activities"].items()):
            out[f"cin_signatures.{sig}"] = (float(val), c.result_id)
    return out


def percentile_withheld(results: AnalysisResults, feature: str) -> bool:
    """Whether too little was covered to rank this feature against TCGA tumours, which were
    measured over nearly the whole genome: under 80% of the autosomal genome covered (or of its
    allele-specific part, for LOH), or too few arms called, by the tools' own flags."""
    tr = results.tool_results
    own = tr.get(feature.split(".", 1)[0])
    flags = {f for r in (own, tr.get("wgii"), tr.get("ploidy")) if r for f in r.qc_flags}
    few_arms = own is not None and "few_arms_called" in own.qc_flags
    return "low_genome_coverage" in flags or few_arms


def compare_results(results: AnalysisResults, store: ReferenceStore) -> list[ReferenceComparison]:
    cohorts = [PANCAN]
    if results.cancer_type and results.cancer_type != PANCAN:
        cohorts.insert(0, results.cancer_type)
    comps: list[ReferenceComparison] = []
    for feature, (value, result_id) in comparable_features(results).items():
        if percentile_withheld(results, feature):
            continue
        for cohort in cohorts:
            if cohort and (c := store.percentile(feature, value, cohort, result_id)):
                comps.append(c)
    return comps
