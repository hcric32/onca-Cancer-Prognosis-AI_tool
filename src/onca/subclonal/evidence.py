"""Is a subclonal population detectable? Gate, fit and reading rules (spec 2026-12-09 §6)."""

from __future__ import annotations

import json
from collections.abc import Callable
from importlib.resources import files
from typing import Literal

import pandas as pd
from pydantic import BaseModel, ConfigDict

from onca.errors import ToolError
from onca.ingest.mutations import MutationSet
from onca.models import TumourProfile
from onca.qc import QCVerdict
from onca.subclonal import backend
from onca.subclonal.convert import join_segments, nrpcc
from onca.tools.base import INPUT_OUTSIDE_VALIDATION
from onca.validation_status import feature_validated

Answer = Literal["yes", "no", "not_enough_data"]

CLONAL_CCF = 0.9
MIN_CLUSTER_SNVS = 2
FIT_CAP = 10_000

REASON_QC = "Input quality fails, so this cannot be judged."
REASON_NO_PURITY = "No tumour purity was given or found, so allele fractions cannot be converted."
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
    validated: bool
    qc_flags: list[str]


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
    """Judge whether a subclonal population is detectable from one tumour's SNVs.

    ``ploidy`` is the ploidy tool's value, used only when the profile has none. The profile's
    purity is used; ``user_purity`` says it came from the user rather than the caller's file.
    The first failing gate refuses, with its own reason line."""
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

    def done(
        answer: Answer,
        reasons: list[str],
        cf: float | None = None,
        ccfs: list[float] | None = None,
        version: str | None = None,
    ) -> SubclonalEvidence:
        validated = (
            feature_validated("subclonal.presence") and INPUT_OUTSIDE_VALIDATION not in flags
        )
        return SubclonalEvidence(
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
        )

    if qc is not None and qc.verdict == "fails":
        return done("not_enough_data", [REASON_QC])
    if purity is None:
        return done("not_enough_data", [REASON_NO_PURITY])
    table, notes = join_segments(ms, profile, purity)
    n_snvs = len(table)
    if any(n.startswith("Only ") for n in notes):
        flags.append("low_snv_overlap")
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
    if answer == "not_enough_data":
        return done(answer, [reason] if reason else [])
    ccfs = [round(float(x), 3) for x in res["cellular_prevalence"]]
    return done(answer, [], cf, ccfs, backend.pyclone_version())
