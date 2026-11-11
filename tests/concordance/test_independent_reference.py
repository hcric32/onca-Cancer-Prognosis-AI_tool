"""Independent-reference checks (registered in docs/validation/independent-reference-checks.md).

Onca's fraction of genome altered, wGII and major-CN fraction on the ASCAT reference are joined,
per patient (primary -01 tumour, first per participant), to Thorsson et al. 2018, cBioPortal and
an independent recount from ABSOLUTE's allele-specific segments. Failures are findings recorded
in the results file, not test failures; the test asserts only that each active check produced
an outcome. Rows are counted at every matching step and the counts are printed and written.
"""

import json
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from onca.config import data_dir
from onca.independent_reference import (
    active_ir_checks,
    disagreement_rows,
    evaluate_ir,
    load_ir_checks,
    verify_reference_files,
)
from onca.reference.pancanatlas import (
    THORSSON_TABLE,
    is_primary,
    read_absolute,
    read_cbioportal_fga,
    read_thorsson,
)
from scripts.validation import _common, independent_recount

pytestmark = pytest.mark.reference

REF_DIR = data_dir() / "reference" / "ascat_tcga_hg19"
VALIDATION = data_dir() / "validation"
PANCAN = VALIDATION / "pancanatlas"
SEGMENTS = PANCAN / "TCGA_mastercalls.abs_segtabs.fixed.txt"
ABS_TABLES = PANCAN / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"
CBIOPORTAL = VALIDATION / "cbioportal_fga.tsv"
ASCAT_PLOIDY = VALIDATION / "ascat_ploidy.tsv"
RECOUNT = VALIDATION / "absolute_recount.tsv"
RESULTS = VALIDATION / "independent_reference_results.json"
DISAGREEMENT = VALIDATION / "doubling_disagreement.tsv"
MATCHING = VALIDATION / "independent_reference_matching.json"

# Where each registered reference_file is read from; hashed against the registry first.
REFERENCE_FILES = {
    THORSSON_TABLE.name: THORSSON_TABLE,
    CBIOPORTAL.name: CBIOPORTAL,
    SEGMENTS.name: SEGMENTS,
}

ONCA_FEATURES = {
    "ploidy.fraction_genome_altered": "onca_fga",
    "wgii.wgii": "onca_wgii",
    "wgd.fraction_major_cn_ge_2": "onca_major_cn_fraction",
    "wgd.wgd": "onca_wgd",
    "ploidy.ploidy": "ascat_ploidy",
}


def _require(path: Path, what: str) -> None:
    if not path.exists():
        pytest.skip(f"{what} not found at {path}.")


def _bool_or_nan(flag: pd.Series, known: pd.Series) -> pd.Series:
    """Boolean calls as objects, NaN where the call is missing (never "not doubled")."""
    out = flag.astype(bool).astype(object)
    out[~known] = np.nan
    return out


def _onca(counts: dict[str, dict[str, int]]) -> pd.DataFrame:
    if not (REF_DIR / "manifest.json").exists():
        pytest.skip("Reference not built; run `pixi run onca reference build`.")
    scalars = _common.scalars(_common.reference_values(REF_DIR))
    summary = _common.ascat_summary()
    c2p = _common.case_to_patient(summary)
    onca = _common.by_patient(scalars[list(ONCA_FEATURES)], c2p).rename(columns=ONCA_FEATURES)
    cancer = summary.set_index("name")["cancer_type"]
    by_patient = pd.Series(cancer.loc[c2p.index].to_numpy(), index=c2p.to_numpy())
    onca.insert(0, "cancer_type", onca.index.map(by_patient))
    onca["onca_wgd"] = _bool_or_nan(onca["onca_wgd"] == 1, onca["onca_wgd"].notna())
    onca.index.name = "patient"
    counts["onca"] = {
        "reference cases": len(scalars),
        "primary -01, one per participant": len(onca),
    }
    return onca


def _thorsson(counts: dict[str, dict[str, int]], onca: pd.Index) -> pd.Series:
    _require(THORSSON_TABLE, "Thorsson 2018 Table S1")
    raw = pd.read_excel(THORSSON_TABLE, sheet_name="PanImmune_MS", usecols=[0])
    series = read_thorsson(THORSSON_TABLE)
    counts["thorsson"] = {
        "rows read": len(raw),
        "after dropping missing (NA/blank/non-numeric)": len(series),
        # Thorsson is one row per participant already (the reader rejects duplicates).
        "one per participant": len(series),
        "matched to Onca": int(series.index.isin(onca).sum()),
    }
    return series


def _cbioportal(counts: dict[str, dict[str, int]], onca: pd.Index) -> pd.Series:
    _require(CBIOPORTAL, "cBioPortal FGA table (scripts/validation/fetch_cbioportal_fga.py)")
    raw = pd.read_csv(CBIOPORTAL, sep="\t", dtype={"sample_id": str})
    numeric = pd.to_numeric(raw["fraction_genome_altered"], errors="coerce").notna()
    series = read_cbioportal_fga(CBIOPORTAL)
    counts["cbioportal"] = {
        "rows read": len(raw),
        "after dropping missing": int(numeric.sum()),
        "primary -01": int((numeric & raw["sample_id"].map(is_primary)).sum()),
        "one per participant": len(series),
        "matched to Onca": int(series.index.isin(onca).sum()),
    }
    return series


def _recount(counts: dict[str, dict[str, int]], onca: pd.DataFrame) -> pd.DataFrame:
    """Write the ASCAT-ploidy TSV and re-run the recount CLI with it (rescaled columns)."""
    _require(SEGMENTS, "ABSOLUTE segments (onca validation fetch)")
    _require(ABS_TABLES, "ABSOLUTE tables (onca validation fetch)")
    ploidy = onca["ascat_ploidy"].dropna().rename("ascat_ploidy")
    ploidy.rename_axis("patient").reset_index().to_csv(ASCAT_PLOIDY, sep="\t", index=False)
    assert ASCAT_PLOIDY.exists(), ASCAT_PLOIDY  # the CLI also rejects a missing file
    assert (
        independent_recount.main(
            [
                "--segments",
                str(SEGMENTS),
                "--tables",
                str(ABS_TABLES),
                "--ascat-ploidy",
                str(ASCAT_PLOIDY),
                "--out",
                str(RECOUNT),
            ]
        )
        == 0
    )
    meta = json.loads(RECOUNT.with_suffix(".meta.json").read_text())
    assert meta["inputs_sha256"]["ascat_ploidy"], "recount ran without the ASCAT-ploidy TSV"
    recount = pd.read_csv(RECOUNT, sep="\t").set_index("patient")
    assert recount["wgii_burrell_rescaled"].notna().any()
    raw_tables = pd.read_csv(ABS_TABLES, sep="\t")
    absolute = read_absolute(ABS_TABLES)
    counts["absolute"] = {
        "table rows read": len(raw_tables),
        "called": int((raw_tables["call status"] == "called").sum()),
        "called, primary -01, one per participant": len(absolute),
        "matched to Onca": int(absolute.index.isin(onca.index).sum()),
        "recount rows (chosen sample has segments)": len(recount),
        "recount wGII present": int(recount["wgii_burrell"].notna().sum()),
        "recount major-CN fraction present": int(recount["major_cn_fraction"].notna().sum()),
        "recount rescaled wGII present": int(recount["wgii_burrell_rescaled"].notna().sum()),
        "recount matched to Onca": int(recount.index.isin(onca.index).sum()),
    }
    # The recount chooses its own sample (same rule); it must agree with Onca's reader.
    shared = absolute.index.intersection(recount.index)
    assert np.allclose(
        absolute.loc[shared, "ploidy"], recount.loc[shared, "absolute_ploidy"], equal_nan=True
    )
    gd = absolute["genome_doublings"]
    return pd.DataFrame(
        {
            "absolute_purity": absolute["purity"],
            "absolute_ploidy": absolute["ploidy"],
            "absolute_wgd": _bool_or_nan(gd >= 1, gd.notna()),
        }
    ).join(
        recount[
            [
                "wgii_burrell",
                "major_cn_fraction",
                "wgii_burrell_rescaled",
                "major_cn_fraction_rescaled",
            ]
        ].rename(
            columns={
                "wgii_burrell": "recount_wgii",
                "major_cn_fraction": "recount_major_cn_fraction",
                "wgii_burrell_rescaled": "recount_wgii_rescaled",
                "major_cn_fraction_rescaled": "recount_major_cn_fraction_rescaled",
            }
        ),
        how="outer",
    )


def build_joined_table(
    counts: dict[str, dict[str, int]] | None = None,
) -> pd.DataFrame:
    """One row per Onca primary-tumour patient with every source left-joined (NaN when a
    source has no value). ``counts`` is filled with the rows kept at each matching step."""
    counts = {} if counts is None else counts
    onca = _onca(counts)
    table = onca.join(_thorsson(counts, onca.index).rename("thorsson_fga"), how="left")
    table = table.join(_cbioportal(counts, onca.index).rename("cbioportal_fga"), how="left")
    table = table.join(_recount(counts, onca), how="left")
    return table


def test_independent_reference_checks() -> None:
    # Stage 1c region checks are run by tests/concordance/test_region_reference.py.
    checks = [c for c in active_ir_checks(load_ir_checks()) if c.statistic != "region_f1"]
    unapproved = [c.id for c in checks if not c.approval_commit]
    if unapproved:
        pytest.skip(f"checks not yet approved by the owner: {', '.join(unapproved)}")
    for path in REFERENCE_FILES.values():
        _require(path, path.name)
    try:
        verify_reference_files(checks, REFERENCE_FILES)
    except ValueError as e:
        pytest.fail(str(e))
    counts: dict[str, dict[str, int]] = {}
    table = build_joined_table(counts)
    for source, steps in counts.items():
        print(f"{source}: " + "; ".join(f"{k} {v}" for k, v in steps.items()))
    run_date = date.today().isoformat()
    outcomes = [evaluate_ir(c, table, run_date) for c in checks]
    for o in outcomes:
        print(
            f"{o.status:12} {o.id}: {o.statistic} ({o.expected}); n={o.n} of {o.n_matched} "
            f"matched; coverage={o.coverage}; median|diff|={o.median_abs_diff}; "
            f"agree={o.agree}; disagree={o.disagree}; bands={o.purity_bands}; reason={o.reason}"
        )
    disagree = disagreement_rows(table)
    print(f"doubling disagreements: {len(disagree)}")
    RESULTS.parent.mkdir(parents=True, exist_ok=True)
    RESULTS.write_text(json.dumps([o.model_dump() for o in outcomes], indent=1))
    disagree.rename_axis("patient").to_csv(DISAGREEMENT, sep="\t")
    MATCHING.write_text(json.dumps(counts, indent=1))
    assert [o.id for o in outcomes] == [c.id for c in checks]
