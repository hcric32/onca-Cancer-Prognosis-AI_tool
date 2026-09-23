import importlib.util
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "check_forbidden_files", Path(__file__).parents[1] / "scripts" / "check_forbidden_files.py"
)
assert _spec is not None and _spec.loader is not None
cff = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cff)


def test_flags_genomic_files() -> None:
    paths = ["src/onca/models.py", "data/tumour.vcf.gz", "x/TCGA-01.segments.txt", "a/b.BAM"]
    assert cff.find_forbidden(paths) == ["data/tumour.vcf.gz", "x/TCGA-01.segments.txt", "a/b.BAM"]


def test_allows_code_and_docs() -> None:
    assert cff.find_forbidden(["README.md", "tests/helpers.py", "pixi.lock"]) == []
