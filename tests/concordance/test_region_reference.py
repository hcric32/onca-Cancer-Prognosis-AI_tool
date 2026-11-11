"""Focal-region independent-reference checks (stage 1c, registered in
docs/validation/independent-reference-checks.md).

Onca's amplified and deep-deleted regions (default gene_cn parameters, exported by
scripts/validation/onca_regions.py) are compared, per patient (primary -01 tumour, first per
participant), with an independent recount of the same region definition on ABSOLUTE's
allele-specific segments (scripts/validation/region_recount.py). Autosomes only. Failures are
findings recorded in the results file, not test failures; the test asserts only that each
active check produced an outcome. Rows are counted at every matching step and the counts are
printed and written.
"""

import json
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from onca.compare.regions import Span
from onca.config import data_dir
from onca.independent_reference import (
    IndependentReferenceCheck,
    active_ir_checks,
    evaluate_region_ir,
    load_ir_checks,
    region_match_counts,
    verify_reference_files,
)
from scripts.validation import _common

pytestmark = pytest.mark.reference

REF_DIR = data_dir() / "reference" / "ascat_tcga_hg19"
VALIDATION = data_dir() / "validation"
SEGMENTS = VALIDATION / "pancanatlas" / "TCGA_mastercalls.abs_segtabs.fixed.txt"
ONCA_REGIONS = VALIDATION / "onca_regions.tsv"
ABS_REGIONS = VALIDATION / "absolute_regions.tsv"
ABS_SAMPLES = VALIDATION / "absolute_region_samples.tsv"
RESULTS = VALIDATION / "region_reference_results.json"
DISAGREEMENT = VALIDATION / "region_disagreement.tsv"
MATCHING = VALIDATION / "region_reference_matching.json"
REFERENCE_FILES = {SEGMENTS.name: SEGMENTS}
AUTOSOMES = {str(i) for i in range(1, 23)}


def _require(path: Path, what: str) -> None:
    if not path.exists():
        pytest.skip(f"{what} not found at {path}.")


def _bool_or_nan(flag: pd.Series, known: pd.Series) -> pd.Series:
    """Boolean calls as objects, NaN where the call is missing (never "not doubled")."""
    out = flag.astype(bool).astype(object)
    out[~known] = np.nan
    return out


def _spans(frame: pd.DataFrame, prefix: str, as_type: str) -> dict[str, list[Span]]:
    """Regions per patient as Spans of the Onca type (reference types are rewritten)."""
    out: dict[str, list[Span]] = {}
    for i, rec in enumerate(frame.itertuples(index=False)):
        span = Span(f"{prefix}{i}", as_type, str(rec.chromosome), int(rec.start), int(rec.end))
        out.setdefault(str(rec.patient), []).append(span)
    return out


def _cohort(counts: dict[str, dict[str, int]]) -> pd.DataFrame:
    """Onca primary-tumour patients (every processed reference case) joined to ABSOLUTE's
    chosen samples: one row per judged tumour, doubling calls NaN where unknown."""
    if not (REF_DIR / "manifest.json").exists():
        pytest.skip("Reference not built; run `pixi run onca reference build`.")
    scalars = _common.scalars(_common.reference_values(REF_DIR))
    summary = _common.ascat_summary()
    c2p = _common.case_to_patient(summary)
    onca = _common.by_patient(scalars[["wgd.wgd"]], c2p).rename(columns={"wgd.wgd": "onca_wgd"})
    cancer = summary.set_index("name")["cancer_type"]
    by_patient = pd.Series(cancer.loc[c2p.index].to_numpy(), index=c2p.to_numpy())
    onca.insert(0, "cancer_type", onca.index.map(by_patient))
    onca["onca_wgd"] = _bool_or_nan(onca["onca_wgd"] == 1, onca["onca_wgd"].notna())
    onca.index.name = "patient"
    samples = pd.read_csv(ABS_SAMPLES, sep="\t").set_index("patient")
    gd = samples["genome_doublings"]
    absolute = pd.DataFrame(
        {
            "absolute_purity": samples["absolute_purity"],
            "absolute_ploidy": samples["absolute_ploidy"],
            "absolute_wgd": _bool_or_nan(gd >= 1, gd.notna()),
        }
    )
    table = onca.join(absolute, how="inner")
    counts["cohort"] = {
        "reference cases processed (store)": len(scalars),
        "primary -01, one per participant (Onca)": len(onca),
        "ABSOLUTE chosen samples (recount)": len(samples),
        "joined on patient (judged tumours)": len(table),
        "judged with Onca doubling call": int(table["onca_wgd"].notna().sum()),
        "judged with ABSOLUTE doubling call": int(table["absolute_wgd"].notna().sum()),
    }
    return table


def build_tables(
    checks: list[IndependentReferenceCheck], counts: dict[str, dict[str, int]]
) -> tuple[pd.DataFrame, dict[str, pd.DataFrame]]:
    """The judged cohort and, per check, one row of region counts per judged tumour
    (zero counts for tumours with no regions on a side). ``counts`` gets the rows kept at
    each matching step."""
    cohort = _cohort(counts)
    c2p = _common.case_to_patient(_common.ascat_summary())
    onca_raw = pd.read_csv(ONCA_REGIONS, sep="\t", dtype={"chromosome": str})
    onca_primary = onca_raw[onca_raw["case"].isin(c2p.index)].copy()
    onca_primary["patient"] = onca_primary["case"].map(c2p)
    onca_auto = onca_primary[onca_primary["chromosome"].isin(AUTOSOMES)]
    onca_in = onca_auto[onca_auto["patient"].isin(cohort.index)]
    ref_raw = pd.read_csv(ABS_REGIONS, sep="\t", dtype={"chromosome": str})
    ref_auto = ref_raw[ref_raw["chromosome"].isin(AUTOSOMES)]
    ref_in = ref_auto[ref_auto["patient"].isin(cohort.index)]
    counts["onca regions"] = {
        "rows read (every chromosome)": len(onca_raw),
        "primary -01, one per participant": len(onca_primary),
        "autosomes": len(onca_auto),
        "in judged cohort": len(onca_in),
    }
    counts["absolute regions"] = {
        "rows read": len(ref_raw),
        "autosomes": len(ref_auto),
        "in judged cohort": len(ref_in),
    }
    tables: dict[str, pd.DataFrame] = {}
    for check in checks:
        assert check.region_type is not None and check.reference_region_type is not None
        o_rows = onca_in[onca_in["type"] == check.region_type]
        r_rows = ref_in[ref_in["type"] == check.reference_region_type]
        o_spans = _spans(o_rows, "o", check.region_type)
        r_spans = _spans(r_rows, "a", check.region_type)
        rows = {
            p: region_match_counts(o_spans.get(p, []), r_spans.get(p, [])) for p in cohort.index
        }
        table = cohort.join(pd.DataFrame.from_dict(rows, orient="index"))
        tables[check.id] = table
        either = (table["onca_n"] > 0) | (table["ref_n"] > 0)
        counts[check.id] = {
            "Onca regions of type": len(o_rows),
            "reference regions of type": len(r_rows),
            "judged tumours": len(table),
            "with both doubling calls": len(table.dropna(subset=["onca_wgd", "absolute_wgd"])),
            "with regions on either side": int(either.sum()),
            "with no regions on either side": int((~either).sum()),
        }
    return cohort, tables


def disagreement_listing(
    cohort: pd.DataFrame, tables: dict[str, pd.DataFrame], checks: list[IndependentReferenceCheck]
) -> pd.DataFrame:
    """Tumours where Onca's and ABSOLUTE's doubling calls differ, with both ploidies and each
    check's region counts."""
    called = cohort.dropna(subset=["onca_wgd", "absolute_wgd"])
    differs = called["onca_wgd"].astype(bool) != called["absolute_wgd"].astype(bool)
    out = called.loc[differs, ["cancer_type", "onca_wgd", "absolute_wgd", "absolute_ploidy"]].copy()
    for c in checks:
        t = tables[c.id].loc[out.index]
        out[f"{c.id}_onca_n"] = t["onca_n"]
        out[f"{c.id}_ref_n"] = t["ref_n"]
    return out.sort_index()


def test_region_reference_checks() -> None:
    checks = [c for c in active_ir_checks(load_ir_checks()) if c.statistic == "region_f1"]
    assert checks, "no active region_f1 checks"
    unapproved = [c.id for c in checks if not c.approval_commit]
    if unapproved:
        pytest.skip(f"checks not yet approved by the owner: {', '.join(unapproved)}")
    _require(SEGMENTS, SEGMENTS.name)
    _require(ONCA_REGIONS, "Onca regions (scripts/validation/onca_regions.py)")
    _require(ABS_REGIONS, "ABSOLUTE regions (scripts/validation/region_recount.py)")
    _require(ABS_SAMPLES, "ABSOLUTE region samples (scripts/validation/region_recount.py)")
    try:
        verify_reference_files(checks, REFERENCE_FILES)
    except ValueError as e:
        pytest.fail(str(e))
    counts: dict[str, dict[str, int]] = {}
    cohort, tables = build_tables(checks, counts)
    for source, steps in counts.items():
        print(f"{source}: " + "; ".join(f"{k} {v}" for k, v in steps.items()))
    run_date = date.today().isoformat()
    outcomes = [evaluate_region_ir(c, tables[c.id], run_date) for c in checks]
    for o in outcomes:
        print(
            f"{o.status:12} {o.id}: {o.statistic} ({o.expected}); n={o.n} of {o.n_matched} "
            f"matched; coverage={o.coverage}; agree={o.agree}; disagree={o.disagree}; "
            f"bands={o.purity_bands}; note={o.note}; reason={o.reason}"
        )
    disagree = disagreement_listing(cohort, tables, checks)
    print(f"doubling disagreements: {len(disagree)}")
    RESULTS.parent.mkdir(parents=True, exist_ok=True)
    RESULTS.write_text(json.dumps([o.model_dump() for o in outcomes], indent=1))
    disagree.rename_axis("patient").to_csv(DISAGREEMENT, sep="\t")
    MATCHING.write_text(json.dumps(counts, indent=1))
    assert [o.id for o in outcomes] == [c.id for c in checks]
