"""Region findings read their own status keys (gene_cn.regions.<call>), not the gene call keys."""

from __future__ import annotations

from pathlib import Path

import pytest

from onca import validation_status as vs
from onca.agent.reruns import save_run
from onca.analysis import CUSTOM_PARAMS_FLAG
from onca.annotation import gene_panel
from onca.evidence.build import live_failed_checks
from onca.figures.data import load_figure_input
from onca.tools.base import INPUT_OUTSIDE_VALIDATION
from onca.validation_wording import join_labels, not_tested
from tests.helpers import patch_unvalidated, patch_validated
from tests.test_gene_cn_validation_by_call import _region_with, _run

AMP = "gene_cn.regions.amplification"


def test_region_keys_present_not_validated() -> None:
    s = vs.load_validation_status()
    assert vs.REGION_CALL_KEYS == {
        "amplification": AMP,
        "deep_deletion": "gene_cn.regions.deep_deletion",
    }
    for key in vs.REGION_CALL_KEYS.values():
        assert s[key].validated is False


def test_region_finding_reads_region_key(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_unvalidated(monkeypatch, "gene_cn.amplification")
    patch_validated(monkeypatch, AMP)
    _, bundle = _run()
    assert _region_with(bundle, "ERBB2").validation.validated is True


def test_region_unvalidated_by_default_even_if_gene_amplification_validated() -> None:
    _, bundle = _run()
    assert vs.feature_validated("gene_cn.amplification")
    assert _region_with(bundle, "ERBB2").validation.validated is False


def test_sex_chromosome_region_not_validated(monkeypatch: pytest.MonkeyPatch) -> None:
    from onca.agent.report import Report, render_markdown
    from onca.evidence.build import run_analysis_with_evidence
    from onca.evidence.explain import validation_word
    from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
    from onca.tools.registry import default_tools
    from tests.helpers import make_profile
    from tests.test_cin_signatures import FakeBackend

    patch_validated(monkeypatch, AMP)
    gene = next(g for g in gene_panel(GenomeBuild.GRCH38) if g.gene == "AR")
    n = chromosome_length(GenomeBuild.GRCH38, "X")
    lo, hi = gene.start - 50_000, gene.end + 50_000
    specs = [(c, 1, chromosome_length(GenomeBuild.GRCH38, c), 2.0, 1.0, 1.0) for c in AUTOSOMES]
    specs += [
        ("X", 1, lo - 1, 2.0, 1.0, 1.0),
        ("X", lo, hi, 10.0, 9.0, 1.0),
        ("X", hi + 1, n, 2.0, 1.0, 1.0),
    ]
    results, bundle = run_analysis_with_evidence(
        make_profile(specs),
        default_tools(FakeBackend()),
        created_at="2026-11-06T00:00:00+00:00",
        sensitivity=False,
    )
    regions = [f for f in bundle.findings if f.id.startswith("region:amplification-X-")]
    assert regions
    for f in regions:
        assert f.validation.validated is False
        assert f.validation.note == vs.SEX_CHROMOSOME_REGION_NOTE
        assert validation_word(f) == join_labels(
            *not_tested("no check covers sex-chromosome regions")
        )
    assert not vs.region_result_validated([], "amplification", "X", ["AR"])
    md = render_markdown(
        Report(
            claims=[],
            removed=[],
            caveats=[],
            methods="m",
            model="fake",
            audit_ids=[],
            ruleset_version="x",
            generated_at="2026-01-01T00:00:00+00:00",
            evidence_sha256="0" * 64,
        ),
        results,
        bundle,
    )
    assert "independent evidence: not tested (no check covers sex-chromosome regions)" in md


def test_custom_params_region_not_validated(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_validated(monkeypatch, AMP)
    assert not vs.region_result_validated([CUSTOM_PARAMS_FLAG], "amplification", "7", [])
    assert not vs.region_result_validated([INPUT_OUTSIDE_VALIDATION], "amplification", "7", [])
    assert not vs.region_result_validated([], "gain", "7", [])
    _, bundle = _run(params={"gene_cn": {"region.max_gap": 250_000}})
    assert _region_with(bundle, "ERBB2").validation.validated is False


def test_call_note_mentions_regions() -> None:
    note = vs.gene_cn_call_note()
    for kind in ("Amplification", "Deep-deletion"):
        assert f"{kind} regions failed their check against ABSOLUTE." in note
    assert (
        "Regions are judged against an independent recount from ABSOLUTE segments; "
        "gene calls against GISTIC." in note
    )


def test_saved_region_finding_loads(tmp_path: Path) -> None:
    results, bundle = _run()
    path = save_run(tmp_path / "run", results, bundle)
    loaded = load_figure_input(path)
    regions = [f for f in loaded.bundle.findings if f.id.startswith("region:")]
    assert regions
    for f in regions:
        live_failed_checks(f, loaded.bundle)
    from onca.agent.report import Report, render_markdown

    report = Report(
        claims=[],
        removed=[],
        caveats=[],
        methods="m",
        model="fake",
        audit_ids=[],
        ruleset_version="x",
        generated_at="2026-01-01T00:00:00+00:00",
        evidence_sha256="0" * 64,
    )
    md = render_markdown(report, loaded.results, loaded.bundle)
    assert "## Findings by genome location" in md and "## Methods" in md
