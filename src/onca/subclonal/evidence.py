"""Is a subclonal population detectable? Gate, fit and reading rules (spec 2026-12-09 §6)."""

from __future__ import annotations

import json
from collections.abc import Callable
from importlib.resources import files
from typing import Any, Literal

import pandas as pd
from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    SerializerFunctionWrapHandler,
    model_serializer,
)

from onca.errors import ToolError
from onca.ingest.mutations import MutationSet
from onca.models import TumourProfile
from onca.qc import QCVerdict
from onca.subclonal import backend
from onca.subclonal.convert import LOW_OVERLAP_FRACTION, join_with_overlap, nrpcc
from onca.tools.base import INPUT_OUTSIDE_VALIDATION, without_absent
from onca.validation_status import feature_validated
from onca.validation_wording import label_words

Answer = Literal["yes", "no", "not_enough_data"]

CLONAL_CCF = 0.9
MIN_CLUSTER_SNVS = 2
FIT_CAP = 10_000

REASON_QC = "Input quality fails, so this cannot be judged."
REASON_NO_PURITY = "No tumour purity was given or found, so allele fractions cannot be converted."
REASON_NO_ALLELES = (
    "Major and minor copy number are missing for too much of the genome, so allele fractions "
    "cannot be converted."
)
REASON_COLLAPSE = "The fit could not separate a clonal group."
REASON_NOT_INSTALLED = "PyClone-VI is not installed, so this was not run."


def reason_few_snvs(n: int, minimum: int) -> str:
    return f"Too few SNVs to judge ({n}; needs {minimum} or more)."


def reason_low_depth(x: float, minimum: float) -> str:
    return f"Read depth is too low to judge (nrpcc {x:.0f}; needs {minimum:.0f} or more)."


def reason_fit_failed(short: str) -> str:
    return f"The fit failed: {short}"


class SubclonalEvidence(BaseModel):
    model_config = ConfigDict(extra="forbid")

    answer: Answer
    reasons: list[str]
    clonal_fraction: float | None
    uncertainty: float | None
    n_snvs: int
    nrpcc: float | None
    purity_used: float | None
    purity_source: Literal["user", "caller", "none"]
    assay: Literal["wgs", "exome", "panel", "not_stated"]
    snv_ccfs: list[float]
    pyclone_version: str | None
    cutoffs: dict[str, float | str]
    validated: bool = Field(description="Presence (the yes/no answer) is validated for this input.")
    qc_flags: list[str]
    notes: list[str] = Field(
        default_factory=list,
        description="Notes from joining the SNVs to the segments (dropped SNVs, low overlap).",
    )
    clonal_fraction_validated: bool = Field(
        default=False,
        description="The clonal fraction is validated for this input (False in older results).",
    )
    labels: str | None = Field(
        default=None,
        description="The two labels of the presence answer; None in results saved before them.",
    )
    clonal_fraction_labels: str | None = Field(
        default=None,
        description="The two labels of the clonal fraction; None in results saved before them.",
    )

    @model_serializer(mode="wrap")
    def _without_absent_labels(self, handler: SerializerFunctionWrapHandler) -> dict[str, Any]:
        return without_absent(handler(self), "labels", "clonal_fraction_labels")


def load_cutoffs() -> dict[str, float | str]:
    text = files("onca").joinpath("data", "subclonal_cutoffs.json").read_text(encoding="utf-8")
    out: dict[str, float | str] = json.loads(text)
    return out


def read_fit(res: pd.DataFrame, cluster_share: float) -> tuple[Answer, float | None, str | None]:
    """Read one PyClone-VI results table: (answer, clonal fraction, refusal reason).

    A cluster counts if it holds at least ``cluster_share`` of the fitted SNVs and 2 SNVs; its
    cancer-cell fraction is the mean cellular prevalence of its SNVs; it is clonal at 0.9 or
    more. Yes = a counted cluster below 0.9; no = none. Clonal fraction = share of fitted SNVs
    in counted clonal clusters. No counted clonal cluster at all means the fit failed to
    separate the clonal group: not enough data."""
    n = len(res)
    if n == 0:
        return "not_enough_data", None, REASON_COLLAPSE
    cl = res.groupby("cluster_id").agg(
        k=("mutation_id", "size"), ccf=("cellular_prevalence", "mean")
    )
    counted = cl[(cl["k"] >= cluster_share * n) & (cl["k"] >= MIN_CLUSTER_SNVS)]
    clonal = counted["ccf"] >= CLONAL_CCF
    if not clonal.any():
        return "not_enough_data", None, REASON_COLLAPSE
    fraction = round(float(counted.loc[clonal, "k"].sum()) / n, 4)
    return ("yes" if (~clonal).any() else "no"), fraction, None


def compute_subclonal(
    profile: TumourProfile,
    ms: MutationSet,
    ploidy: float | None,
    qc: QCVerdict | None,
    assay: str,
    cutoffs: dict[str, float | str] | None = None,
    run: Callable[..., pd.DataFrame] = backend.run_pyclone,
    *,
    user_purity: bool = False,
) -> SubclonalEvidence:
    """The subclonal evidence alone; see ``subclonal_with_table``."""
    return subclonal_with_table(
        profile, ms, ploidy, qc, assay, cutoffs, run, user_purity=user_purity
    )[0]


def subclonal_with_table(
    profile: TumourProfile,
    ms: MutationSet,
    ploidy: float | None,
    qc: QCVerdict | None,
    assay: str,
    cutoffs: dict[str, float | str] | None = None,
    run: Callable[..., pd.DataFrame] = backend.run_pyclone,
    *,
    user_purity: bool = False,
) -> tuple[SubclonalEvidence, pd.DataFrame | None]:
    """Judge whether a subclonal population is detectable from one tumour's SNVs.

    ``ploidy`` is the ploidy tool's value, used only when the profile has none. The profile's
    purity is used; ``user_purity`` says it came from the user rather than the caller's file.
    The first failing gate refuses, with its own reason line. Also returns the joined SNV table
    with each SNV's fitted cancer-cell fraction (``ccf``, NaN where no fit gave one), or None
    when the run stopped before the join (QC fails, no purity). The table holds positions: it is
    local data and never goes to the chat model."""
    cut = dict(load_cutoffs() if cutoffs is None else cutoffs)
    assay_v: Literal["wgs", "exome", "panel", "not_stated"] = (
        assay if assay in ("wgs", "exome", "panel") else "not_stated"  # type: ignore[assignment]
    )
    flags: list[str] = []
    if assay_v != "wgs":
        flags.append(INPUT_OUTSIDE_VALIDATION)
    purity = profile.purity
    source: Literal["user", "caller", "none"] = (
        "none" if purity is None else ("user" if user_purity else "caller")
    )
    min_snvs = int(cut["min_snvs"])
    min_nrpcc = float(cut["min_nrpcc"])
    share = float(cut["cluster_share"])
    n_snvs = len(ms.snvs)
    depth: float | None = None
    joined: pd.DataFrame | None = None
    notes: list[str] = []

    def done(
        answer: Answer,
        reasons: list[str],
        cf: float | None = None,
        ccfs: list[float] | None = None,
        version: str | None = None,
        fitted: pd.DataFrame | None = None,
    ) -> tuple[SubclonalEvidence, pd.DataFrame | None]:
        # Too few SNVs inside the segments: the files may not belong together.
        inside = not {INPUT_OUTSIDE_VALIDATION, "low_snv_overlap"} & set(flags)
        validated = feature_validated("subclonal.presence") and inside
        cf_validated = feature_validated("subclonal.clonal_fraction") and inside
        table_out: pd.DataFrame | None = None
        if joined is not None:
            table_out = joined.copy()
            table_out["ccf"] = float("nan")
            if fitted is not None:
                by_id = fitted.drop_duplicates("mutation_id").set_index("mutation_id")
                table_out["ccf"] = table_out["mutation_id"].map(by_id["cellular_prevalence"])
        out = SubclonalEvidence(
            answer=answer,
            reasons=reasons,
            clonal_fraction=cf,
            uncertainty=float(cut["clonal_fraction_uncertainty"]) if cf is not None else None,
            n_snvs=n_snvs,
            nrpcc=depth,
            purity_used=purity,
            purity_source=source,
            assay=assay_v,
            snv_ccfs=ccfs or [],
            pyclone_version=version,
            cutoffs=cut,
            validated=validated,
            qc_flags=flags,
            notes=notes,
            clonal_fraction_validated=cf_validated,
            labels=label_words("subclonal.presence", outside=not inside),
            clonal_fraction_labels=label_words("subclonal.clonal_fraction", outside=not inside),
        )
        return out, table_out

    if qc is not None and qc.verdict == "fails":
        return done("not_enough_data", [REASON_QC])
    if purity is None:
        return done("not_enough_data", [REASON_NO_PURITY])
    table, notes, overlap = join_with_overlap(ms, profile, purity)
    joined = table
    n_snvs = len(table)
    if overlap is not None and overlap < LOW_OVERLAP_FRACTION:
        flags.append("low_snv_overlap")
    # The rule of every allele-dependent output: checks S1 and S2 used allele-specific input.
    if not profile.has_allele_specific:
        return done("not_enough_data", [REASON_NO_ALLELES])
    if len(table) < min_snvs:
        return done("not_enough_data", [reason_few_snvs(n_snvs, min_snvs)])
    used_ploidy = profile.ploidy if profile.ploidy is not None else ploidy
    if used_ploidy is None:
        used_ploidy = 2.0
        flags.append("ploidy_assumed_2")
    depth = nrpcc(table, purity, used_ploidy)
    if depth < min_nrpcc:
        return done("not_enough_data", [reason_low_depth(depth, min_nrpcc)])
    fit_table = table
    if len(table) > FIT_CAP:
        fit_table = table.sample(n=FIT_CAP, random_state=backend.SEED)
        flags.append(f"snvs_capped_at_{FIT_CAP}")
    try:
        res = run(fit_table)
    except backend.PycloneMissing:
        return done("not_enough_data", [REASON_NOT_INSTALLED])
    except ToolError as exc:
        return done("not_enough_data", [reason_fit_failed(str(exc))])
    answer, cf, reason = read_fit(res, share)
    version = backend.pyclone_version()
    if answer == "not_enough_data":
        return done(answer, [reason] if reason else [], version=version, fitted=res)
    ccfs = [round(float(x), 3) for x in res["cellular_prevalence"]]
    return done(answer, [], cf, ccfs, version, res)
