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


CALLER_OUTPUTS = [
    "x/tumour.cns",
    "x/tumour.cnr",
    "x/tumour.cncf",
    "x/tumour.cncf.txt",
    "x/tumour.purple.cnv.somatic.tsv",
    "out/results.json",
]


def test_flags_caller_outputs_and_results() -> None:
    assert cff.find_forbidden(CALLER_OUTPUTS) == CALLER_OUTPUTS


def test_allows_results_schema_and_generic_tsv() -> None:
    assert cff.find_forbidden(["docs/contracts/results.schema.json", "docs/table.tsv"]) == []


def test_evidence_bundles_forbidden() -> None:
    paths = ["out/evidence/segments.csv", "out/evidence/findings.json", "x/evidence/manifest.json"]
    assert cff.find_forbidden(paths) == paths
    assert cff.find_forbidden(["docs/evidence-notes.md"]) == []


def test_gitignore_blocks_caller_outputs_and_results() -> None:
    patterns = set((Path(__file__).parents[1] / ".gitignore").read_text().splitlines())
    expected = {"*.cns", "*.cnr", "*.cncf", "*.cncf.txt", "*.cnv.somatic.tsv", "results.json"}
    assert expected <= patterns


def test_figure_output_forbidden() -> None:
    paths = [
        "out/figures/index.html",
        "out/figures/fig1.svg",
        "out/figures/fig2.png",
        "out/figures/fig3.pdf",
        "out/figures/fig1.vl.json",
        "out/figures/figures.json",
        "out/figures/notes.txt",
        "out\\figures\\fig4.svg",
    ]
    assert cff.find_forbidden(paths) == paths
    assert cff.find_forbidden(["docs/figures-notes.md", "src/onca/figures/charts.py"]) == []


def test_comparison_output_forbidden() -> None:
    paths = [
        "cmp/comparison.json",
        "out/tables/arms.tsv",
        "x/tables/difference.tsv",
        "x/tables/columns.json",
    ]
    assert cff.find_forbidden(paths) == paths
    assert cff.find_forbidden(["docs/tables/arms.md", "docs/arms.tsv"]) == []


def test_gitignore_blocks_comparison_output() -> None:
    patterns = set((Path(__file__).parents[1] / ".gitignore").read_text().splitlines())
    assert "comparison.json" in patterns
