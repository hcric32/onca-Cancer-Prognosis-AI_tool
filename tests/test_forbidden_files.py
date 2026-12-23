import importlib.util
import subprocess
from pathlib import Path

import pytest

from onca.evidence.model import COLUMNS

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


GZIPPED = ["P01.seg.gz", "x/P02.maf.gz", "P03.segments.txt.gz", "a.cns.gz", "b.CNR.GZ"]


def test_flags_gzipped_genomic_files() -> None:
    assert cff.find_forbidden(GZIPPED) == GZIPPED


def test_flags_onca_reports_but_not_the_page_template() -> None:
    paths = ["out/report.md", "report.json", "out\\report.html"]
    assert cff.find_forbidden(paths) == paths
    allowed = ["src/onca/ui/templates/report.html", "docs/site-report.md", "src/onca/report.py"]
    assert cff.find_forbidden(allowed) == []


def _repo(tmp_path: Path, names: list[str]) -> None:
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    for name in names:
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_text("synthetic\n")


def test_main_sees_tracked_names_that_are_not_ascii(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    _repo(tmp_path, ["pati\u00ebnt_01.seg", "two words.maf.gz", "ok.py"])
    monkeypatch.chdir(tmp_path)
    subprocess.run(["git", "add", "-f", "."], check=True)
    assert cff.main() == 1
    err = capsys.readouterr().err
    assert err.count("FORBIDDEN") == 2 and "01.seg" in err and "two words.maf.gz" in err


def test_gitignore_stops_every_forbidden_kind(tmp_path: Path) -> None:
    """Each forbidden ending, plain and gzipped, and each report file is ignored by git."""
    kinds = [f"x{s}" if s.startswith(".") else s for s in cff.FORBIDDEN_SUFFIXES]
    names = [*kinds, *(f"{k}.gz" for k in kinds), "out/report.md", "report.json", "report.html"]
    names += [f"out/evidence/{name}" for name in cff.EVIDENCE_FILES]
    template = "src/onca/ui/templates/report.html"
    _repo(tmp_path, [template])
    root = Path(__file__).parents[1]
    (tmp_path / ".gitignore").write_text((root / ".gitignore").read_text())
    done = subprocess.run(
        ["git", "-C", str(tmp_path), "check-ignore", "--stdin"],
        input="\n".join([*names, template]),
        capture_output=True,
        text=True,
    )
    assert sorted(set(names) - set(done.stdout.split("\n"))) == []
    assert template not in done.stdout.split("\n")


def test_every_evidence_table_is_forbidden() -> None:
    """snvs.csv holds patient mutations; a table added to the bundle must be added here too."""
    assert "snvs" in COLUMNS
    paths = [f"out/evidence/{table}.csv" for table in COLUMNS]
    assert cff.find_forbidden(paths) == paths


def test_flags_index_and_parquet_files() -> None:
    paths = ["a/tumour.vcf.gz.tbi", "a/values.parquet"]
    assert cff.find_forbidden(paths) == paths
