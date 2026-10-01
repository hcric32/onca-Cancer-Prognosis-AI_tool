"""Published-concordance tests (spec §8). Require `onca reference build` to have run."""

import numpy as np
import pandas as pd
import pytest
from scipy.stats import pearsonr

from onca.config import data_dir
from onca.reference.store import ReferenceStore
from tests.concordance.metrics import signature_concordance

pytestmark = pytest.mark.reference

REF_DIR = data_dir() / "reference" / "ascat_tcga_hg19"
DREWS = data_dir() / "validation" / "drews2022_tcga_activities.tsv"


@pytest.fixture(scope="module")
def wide() -> pd.DataFrame:
    if not (REF_DIR / "manifest.json").exists():
        pytest.skip("Reference not built; run `pixi run onca reference build`.")
    values = ReferenceStore.load(REF_DIR, all_features=True).values
    return values.pivot_table(index="case", columns="feature", values="value")


def test_wgd_agreement(wide: pd.DataFrame) -> None:
    both = wide[["wgd.wgd", "ascat.wgd"]].dropna()
    agreement = float((both["wgd.wgd"] == both["ascat.wgd"]).mean())
    print(f"WGD agreement: {agreement:.3f} over {len(both)} cases")
    assert agreement >= 0.90


def test_ploidy_concordance(wide: pd.DataFrame) -> None:
    both = wide[["ploidy.segment_weighted_ploidy", "ascat.ploidy"]].dropna()
    r = float(pearsonr(both.iloc[:, 0], both.iloc[:, 1]).statistic)
    mad = float(np.median(np.abs(both.iloc[:, 0] - both.iloc[:, 1])))
    print(f"Ploidy Pearson r={r:.3f}, median |diff|={mad:.3f} over {len(both)} cases")
    assert r >= 0.95
    assert mad <= 0.10


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Whole-number ASCAT input is outside the CIN method's validated input; this M1a check "
        "stays in force (threshold unchanged) and documents that failure. Validation on "
        "unrounded input: test_cin_unrounded_concordance.py (log entry 2026-10-01)."
    ),
)
def test_cin_signatures_match_published(wide: pd.DataFrame) -> None:
    if not DREWS.exists():
        pytest.skip(f"Published activities not found at {DREWS}.")
    published = pd.read_csv(DREWS, sep="\t").set_index("case")
    ours = wide[[c for c in wide.columns if c.startswith("cin_signatures.")]]
    ours.columns = [c.removeprefix("cin_signatures.") for c in ours.columns]
    result = signature_concordance(ours, published)
    for line in result.report_lines():
        print(f"  {line}")
    print(
        f"CX median Spearman rho={result.median_rho:.3f} over {result.n_cases} cases, "
        f"{len(result.rhos)} correlatable signatures ({len(result.constant)} constant)"
    )
    assert result.n_cases >= 1000
    # A signature constant in Onca's output while the published values vary is a failure
    # in its own right, even though it is excluded from the median.
    assert not result.collapsed, f"constant in Onca output only: {result.collapsed}"
    assert result.median_rho >= 0.80
