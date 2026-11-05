"""Known-biology validation checks (registered in docs/validation/known-biology-checks.md)."""

import json
from datetime import date

import pandas as pd
import pytest

from onca.config import data_dir
from onca.known_biology import active_checks, evaluate, load_checks
from onca.reference.manifest import ReferenceManifest
from onca.reference.store import ReferenceStore

pytestmark = pytest.mark.reference

REF_DIR = data_dir() / "reference" / "ascat_tcga_hg19"


@pytest.fixture(scope="module")
def manifest() -> ReferenceManifest:
    path = REF_DIR / "manifest.json"
    if not path.exists():
        pytest.skip("Reference not built; run `pixi run onca reference build`.")
    m = ReferenceManifest.model_validate_json(path.read_text())
    if m.git_commit is None:
        pytest.skip(
            "Reference built before known-biology validation; rebuild with `onca reference build`."
        )
    return m


def test_requires_fresh_reference(manifest: ReferenceManifest) -> None:
    assert manifest.git_commit


CIN_TABLE = data_dir() / "validation" / "cin_unrounded_activities.tsv"
RESULTS = data_dir() / "validation" / "known_biology_results.json"


@pytest.fixture(scope="module")
def reference_values(manifest: ReferenceManifest) -> pd.DataFrame:
    return ReferenceStore.load(REF_DIR, all_features=True).values


@pytest.fixture(scope="module")
def cin_values() -> pd.DataFrame:
    if not CIN_TABLE.exists():
        pytest.skip(
            "Unrounded CIN table missing; run `pixi run python "
            "scripts/validation/cin_unrounded_activities.py`."
        )
    table = pd.read_csv(CIN_TABLE, sep="\t")
    return table.dropna(subset=["cancer_type"])


def test_known_biology_checks(reference_values: pd.DataFrame, cin_values: pd.DataFrame) -> None:
    """Run every active registered check. Failures are findings recorded in the results
    file, not test failures; the test asserts only that each check produced an outcome."""
    run_date = date.today().isoformat()
    datasets = {"reference": reference_values, "cin_unrounded": cin_values}
    checks = active_checks(load_checks())
    outcomes = [evaluate(c, datasets[c.dataset], run_date) for c in checks]
    for o in outcomes:
        print(f"{o.status:12} {o.id}: observed {o.observed}; expected {o.expected}; {o.statistic}")
    RESULTS.parent.mkdir(parents=True, exist_ok=True)
    RESULTS.write_text(json.dumps([o.model_dump() for o in outcomes], indent=1))
    assert [o.id for o in outcomes] == [c.id for c in checks]
