"""M1a+ pre-registered concordance tests (spec §6; docs/validation/concordance-thresholds.md).

Independent checks join Onca's reference output to the TCGA PanCanAtlas files on the
12-character patient barcode, primary tumours (sample type 01) only. Implementation checks
compare Onca with ASCAT's own summary columns over every reference case. Thresholds are the
pre-registered ones and must never be changed after results are seen.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.stats import pearsonr, spearmanr

from onca.annotation import gene_panel, gistic_symbol_matches
from onca.config import data_dir
from onca.genome import GenomeBuild
from onca.reference.pancanatlas import (
    is_primary,
    patient_barcode,
    read_absolute,
    read_gistic_thresholded,
    read_taylor,
)
from onca.reference.store import ReferenceStore
from tests.concordance.metrics import cohen_kappa

pytestmark = pytest.mark.reference

REF_DIR = data_dir() / "reference" / "ascat_tcga_hg19"
ASCAT_SUMMARY = data_dir() / "reference" / "raw" / "ascat_tcga_hg19" / "summary.tsv"
PANCAN = data_dir() / "validation" / "pancanatlas"
TAYLOR = PANCAN / "PANCAN_ArmCallsAndAneuploidyScore_092817.txt"
ABSOLUTE = PANCAN / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"
GISTIC = PANCAN / "all_thresholded.by_genes_whitelisted.tsv"

ARM_PREFIX = "aneuploidy.arm_call."
GENE_PREFIX = "gene_cn.state."


def _require(path: Path, what: str) -> None:
    if not path.exists():
        pytest.skip(f"{what} not found at {path}; run `onca validation fetch`.")


@pytest.fixture(scope="module")
def values() -> pd.DataFrame:
    if not (REF_DIR / "manifest.json").exists():
        pytest.skip("Reference not built; run `pixi run onca reference build`.")
    return ReferenceStore.load(REF_DIR, all_features=True).values


@pytest.fixture(scope="module")
def scalars(values: pd.DataFrame) -> pd.DataFrame:
    """Scalar features, one row per reference case (all cases, for implementation checks)."""
    mask = ~values["feature"].str.startswith((ARM_PREFIX, GENE_PREFIX))
    return values[mask].pivot_table(index="case", columns="feature", values="value")


@pytest.fixture(scope="module")
def case_to_patient() -> pd.Series:
    """Reference case name -> patient barcode, for primary-tumour (01) cases only."""
    _require(ASCAT_SUMMARY, "ASCAT summary")
    summary = pd.read_csv(ASCAT_SUMMARY, sep="\t", usecols=["name", "barcodeTumour"])
    summary = summary[summary["barcodeTumour"].map(is_primary)]
    summary = summary.assign(patient=summary["barcodeTumour"].map(patient_barcode))
    summary = summary.sort_values("barcodeTumour").drop_duplicates("patient")
    return summary.set_index("name")["patient"]


@pytest.fixture(scope="module")
def primary(scalars: pd.DataFrame, case_to_patient: pd.Series) -> pd.DataFrame:
    """Scalar features indexed by patient barcode, primary tumours only."""
    shared = scalars.index.intersection(case_to_patient.index)
    out = scalars.loc[shared]
    out.index = case_to_patient.loc[shared].to_numpy()
    return out


def _long_by_patient(
    values: pd.DataFrame, prefix: str, case_to_patient: pd.Series, key: str
) -> pd.DataFrame:
    rows = values[values["feature"].str.startswith(prefix)]
    rows = rows[rows["case"].isin(case_to_patient.index)]
    return pd.DataFrame(
        {
            "patient": rows["case"].map(case_to_patient).to_numpy(),
            key: rows["feature"].str.removeprefix(prefix).to_numpy(),
            "onca": rows["value"].astype(int).to_numpy(),
        }
    )


@pytest.fixture(scope="module")
def taylor() -> pd.DataFrame:
    _require(TAYLOR, "Taylor 2018 arm calls")
    return read_taylor(TAYLOR)


@pytest.fixture(scope="module")
def absolute() -> pd.DataFrame:
    _require(ABSOLUTE, "ABSOLUTE master calls")
    return read_absolute(ABSOLUTE)


@pytest.fixture(scope="module")
def gene_pairs(values: pd.DataFrame, case_to_patient: pd.Series) -> pd.DataFrame:
    """(patient, panel gene) pairs present in both Onca gene_cn and GISTIC.

    GISTIC rows use 2015-era symbols; panel genes whose symbol differs are mapped through
    the panel meta's Entrez-ID matches (gistic_symbol_matches), so e.g. NSD2 joins WHSC1.
    """
    _require(GISTIC, "GISTIC2 thresholded table")
    to_gistic = gistic_symbol_matches()
    genes = {g.gene for g in gene_panel(GenomeBuild.GRCH37)}
    from_gistic = {to_gistic[g]: g for g in genes if g in to_gistic}
    gistic = read_gistic_thresholded(GISTIC, genes={to_gistic.get(g, g) for g in genes})
    gistic.index = pd.Index([from_gistic.get(s, s) for s in gistic.index])
    gistic_long = gistic.stack().rename("gistic").reset_index()
    gistic_long.columns = pd.Index(["gene", "patient", "gistic"])
    ours = _long_by_patient(values, GENE_PREFIX, case_to_patient, "gene")
    return ours.merge(gistic_long, on=["patient", "gene"], how="inner")


# --- Independent validation (PanCanAtlas) ---


def test_aneuploidy_score_vs_taylor(primary: pd.DataFrame, taylor: pd.DataFrame) -> None:
    both = primary[["aneuploidy.score"]].join(taylor["aneuploidy_score"], how="inner").dropna()
    rho = float(spearmanr(both.iloc[:, 0], both.iloc[:, 1]).statistic)
    mad = float(np.median(np.abs(both.iloc[:, 0] - both.iloc[:, 1])))
    print(f"Aneuploidy score: Spearman rho={rho:.3f}, median |diff|={mad:.2f} over {len(both)}")
    assert rho >= 0.80
    assert mad <= 3


def test_arm_calls_vs_taylor(
    values: pd.DataFrame, case_to_patient: pd.Series, taylor: pd.DataFrame
) -> None:
    ours = _long_by_patient(values, ARM_PREFIX, case_to_patient, "arm")
    arm_cols = [c for c in taylor.columns if c not in ("cancer_type", "aneuploidy_score")]
    theirs = taylor[arm_cols].stack().rename("taylor").reset_index()
    theirs.columns = pd.Index(["patient", "arm", "taylor"])
    pairs = ours.merge(theirs.dropna(), on=["patient", "arm"], how="inner")
    agreement = float((pairs["onca"] == pairs["taylor"].astype(int)).mean())
    kappa = cohen_kappa(pairs["onca"].tolist(), pairs["taylor"].astype(int).tolist())
    print(
        f"Arm calls: agreement={agreement:.3f}, kappa={kappa:.3f} over {len(pairs)} "
        f"(case, arm) pairs from {pairs['patient'].nunique()} cases"
    )
    assert agreement >= 0.85
    assert kappa >= 0.70


def test_wgd_vs_absolute(primary: pd.DataFrame, absolute: pd.DataFrame) -> None:
    both = primary[["wgd.wgd"]].join(absolute["genome_doublings"], how="inner").dropna()
    agreement = float(((both["genome_doublings"] >= 1) == (both["wgd.wgd"] == 1)).mean())
    print(f"WGD vs ABSOLUTE genome doublings >= 1: agreement={agreement:.3f} over {len(both)}")
    assert agreement >= 0.85


def test_ploidy_vs_absolute(primary: pd.DataFrame, absolute: pd.DataFrame) -> None:
    both = (
        primary[["ploidy.segment_weighted_ploidy"]].join(absolute["ploidy"], how="inner").dropna()
    )
    r = float(pearsonr(both.iloc[:, 0], both.iloc[:, 1]).statistic)
    print(f"Ploidy vs ABSOLUTE: Pearson r={r:.3f} over {len(both)} cases")
    assert r >= 0.85


def test_gene_amplification_vs_gistic(gene_pairs: pd.DataFrame) -> None:
    ours = (gene_pairs["onca"] == 2).tolist()
    theirs = (gene_pairs["gistic"] == 2).tolist()
    kappa = cohen_kappa(ours, theirs)
    print(
        f"Gene amplification: kappa={kappa:.3f} over {len(gene_pairs)} (case, gene) pairs "
        f"({gene_pairs['patient'].nunique()} cases, {gene_pairs['gene'].nunique()} genes; "
        f"Onca amp={sum(ours)}, GISTIC +2={sum(theirs)})"
    )
    assert kappa >= 0.50


def test_gene_deep_deletion_vs_gistic(gene_pairs: pd.DataFrame) -> None:
    ours = (gene_pairs["onca"] == -2).tolist()
    theirs = (gene_pairs["gistic"] == -2).tolist()
    kappa = cohen_kappa(ours, theirs)
    print(
        f"Gene deep deletion: kappa={kappa:.3f} over {len(gene_pairs)} (case, gene) pairs "
        f"(Onca deep_del={sum(ours)}, GISTIC -2={sum(theirs)})"
    )
    assert kappa >= 0.40


# --- Implementation checks (same ASCAT segments) ---


def test_loh_fraction_vs_ascat(scalars: pd.DataFrame) -> None:
    both = scalars[["loh.loh_fraction", "ascat.LOH"]].dropna()
    r = float(pearsonr(both.iloc[:, 0], both.iloc[:, 1]).statistic)
    mad = float(np.median(np.abs(both.iloc[:, 0] - both.iloc[:, 1])))
    print(f"LOH fraction vs ASCAT LOH: Pearson r={r:.3f}, median |diff|={mad:.4f} over {len(both)}")
    assert r >= 0.95
    assert mad <= 0.02


def test_homdel_fraction_vs_ascat(scalars: pd.DataFrame) -> None:
    both = scalars[["loh.homdel_fraction", "ascat.homdel_fraction"]].dropna()
    r = float(pearsonr(both.iloc[:, 0], both.iloc[:, 1]).statistic)
    print(f"Homdel fraction vs ASCAT homdel_fraction: Pearson r={r:.3f} over {len(both)}")
    assert r >= 0.95


def test_wgii_vs_ascat_gi(scalars: pd.DataFrame) -> None:
    both = scalars[["wgii.wgii", "ascat.GI"]].dropna()
    r = float(pearsonr(both.iloc[:, 0], both.iloc[:, 1]).statistic)
    print(f"wGII vs ASCAT GI: Pearson r={r:.3f} over {len(both)} cases")
    assert r >= 0.90
