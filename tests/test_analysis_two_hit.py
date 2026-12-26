"""The two-hit check in the analysis run and results.json."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest

from onca.annotation import gene_panel
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.model import EvidenceBundle
from onca.genome import GenomeBuild, chromosome_length
from onca.ingest.annotated import AnnotatedSet, read_annotated
from onca.ingest.mutations import read_mutations
from onca.models import TumourProfile
from onca.qc import QCVerdict
from onca.results import AnalysisResults, read_results, write_results
from onca.subclonal import backend
from onca.tools.registry import default_tools
from onca.two_hit.model import GeneTwoHit
from onca.two_hit.rules import compute_two_hit
from tests.helpers import make_profile
from tests.test_analysis_subclonal import Fake
from tests.test_cin_signatures import FakeBackend

DATA = Path(__file__).parent / "data"
BUILD = GenomeBuild.GRCH38
GENES = {g.gene: g for g in gene_panel(BUILD)}
OUTSIDE_NOTE = (
    "Not used in the tumour suppressor check: 1 mutation outside the gene the file names."
)


def two_hit_maf(path: Path) -> Path:
    """Two samples. T1 has a TP53 nonsense mutation, an RB1 row far outside RB1, and 150 SNVs."""
    lines = [
        "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\t"
        "Tumor_Seq_Allele2\tVariant_Classification\tHGVSp_Short\tTumor_Sample_Barcode\t"
        "t_ref_count\tt_alt_count"
    ]

    def row(gene: str, chrom: str, at: int, effect: str, sample: str = "T1") -> None:
        lines.append(f"{gene}\tchr{chrom}\t{at}\t{at}\tC\tT\t{effect}\tp.R1*\t{sample}\t60\t40")

    row("TP53", "17", GENES["TP53"].start + 100, "Nonsense_Mutation")
    row("RB1", "13", 1_000_000, "Nonsense_Mutation")
    row("PTEN", "10", GENES["PTEN"].start + 100, "Nonsense_Mutation", sample="T2")
    for i in range(150):
        row(f"G{i}", "1", 1000 + i, "Silent")
    path.write_text("\n".join(lines) + "\n")
    return path


def _profile() -> TumourProfile:
    """Two copies everywhere except a deep deletion over CDKN2A."""
    gene = GENES["CDKN2A"]
    start, end = gene.start - 50_000, gene.end + 50_000
    specs = [
        (c, 1, chromosome_length(BUILD, c), 2.0, 1.0, 1.0)
        for c in map(str, range(1, 23))
        if c != gene.chromosome
    ]
    c = gene.chromosome
    specs += [
        (c, 1, start - 1, 2.0, 1.0, 1.0),
        (c, start, end, 0.0, 0.0, 0.0),
        (c, end + 1, chromosome_length(BUILD, c), 2.0, 1.0, 1.0),
    ]
    return make_profile(specs, purity=0.6, ploidy=2.0)


def _analyse(
    maf: Path | None, annotated: AnnotatedSet | None = None, **kw: Any
) -> tuple[AnalysisResults, EvidenceBundle]:
    return run_analysis_with_evidence(
        _profile(),
        default_tools(FakeBackend()),
        "BRCA",
        created_at="2026-12-25T00:00:00+00:00",
        mutations=read_mutations(maf, "T1", build=BUILD) if maf is not None else None,
        annotated=annotated,
        assay="wgs",
        **kw,
    )


def _gene(results: AnalysisResults, gene: str) -> GeneTwoHit:
    assert results.two_hit is not None
    return next(g for g in results.two_hit.genes if g.gene == gene)


@pytest.fixture
def maf(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    monkeypatch.setattr(backend, "run_pyclone", Fake())
    return two_hit_maf(tmp_path / "m.maf")


@pytest.fixture
def annotated(maf: Path) -> AnnotatedSet:
    return read_annotated(maf, "T1", build=BUILD)


def test_block_saved_and_reloaded(maf: Path, annotated: AnnotatedSet, tmp_path: Path) -> None:
    results, _ = _analyse(maf, annotated)
    assert results.two_hit is not None
    assert (results.two_hit.state, results.two_hit.assay) == ("with_mutations", "wgs")
    assert _gene(results, "TP53").answer == "one_hit"
    path = tmp_path / "results.json"
    write_results(results, path)
    assert read_results(path).two_hit == results.two_hit


def test_old_results_load() -> None:
    data = json.loads((DATA / "results_pre_qc.json").read_text())
    assert "two_hit" not in data
    assert AnalysisResults.model_validate(data).two_hit is None


def test_without_file_deleted_gene_still_answered() -> None:
    results, _ = _analyse(None)
    assert results.two_hit is not None
    assert results.two_hit.state == "without_mutations"
    assert _gene(results, "CDKN2A").answer == "two_hits"
    assert _gene(results, "TP53").reason == "no_mutation_file"


def test_subclonal_identical(maf: Path, annotated: AnnotatedSet) -> None:
    without, _ = _analyse(maf)
    with_, _ = _analyse(maf, annotated)
    assert without.subclonal is not None
    assert with_.subclonal == without.subclonal


def test_nothing_else_changes(maf: Path, annotated: AnnotatedSet) -> None:
    """Every tool, the evidence and all other fields are the same with and without the file's
    annotations; only the block and its reader's notes differ."""
    without, bundle_without = _analyse(maf)
    with_, bundle_with = _analyse(maf, annotated)
    assert with_.two_hit != without.two_hit
    for results in (with_, without):
        for r in results.tool_results.values():
            r.provenance.runtime_seconds = 0.0  # differs between any two runs
    changed = {"two_hit", "ingest_notes"}
    assert with_.model_dump(exclude=changed) == without.model_dump(exclude=changed)
    assert bundle_with == bundle_without


def test_reader_notes_are_kept(maf: Path, annotated: AnnotatedSet) -> None:
    assert annotated.notes == (OUTSIDE_NOTE,)
    without, _ = _analyse(maf)
    with_, _ = _analyse(maf, annotated)
    assert with_.ingest_notes == [*without.ingest_notes, OUTSIDE_NOTE]


def test_uses_the_input_quality_verdict_and_original_profile(
    maf: Path, annotated: AnnotatedSet
) -> None:
    qc = QCVerdict(
        verdict="fails",
        checks=[],
        not_run=[],
        thresholds_approved=True,
        registry_version="t",
        purity=0.6,
        deep_deletion_purity_note=False,
    )
    params = {"gene_cn": {"gene.deep_deletion_cn": 0.3}}
    results, _ = _analyse(maf, annotated, quality=qc, params=params)
    assert results.two_hit == compute_two_hit(_profile(), annotated, "wgs", qc)
    assert _gene(results, "PTEN").reason == "input_quality"


def test_damaged_file_error_does_not_quote_the_file(tmp_path: Path) -> None:
    path = tmp_path / "results.json"
    path.write_text(json.dumps({"two_hit": {"state": "p.R213*"}}))
    with pytest.raises(ValueError) as err:
        read_results(path)
    assert "two_hit" in str(err.value) and "p.R213*" not in str(err.value)
