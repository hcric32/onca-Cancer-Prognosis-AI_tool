"""Known-biology validation checks (registered in docs/validation/concordance-thresholds.md)."""

import pytest

from onca.config import data_dir
from onca.reference.manifest import ReferenceManifest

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
