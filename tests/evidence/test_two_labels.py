"""The two labels on findings and tool results (label split, 2026-12-27, stage 3)."""

from __future__ import annotations

import functools
import hashlib

import pytest

from onca.agent.report import evidence_sha256, report_limits
from onca.annotation import gene_panel
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.explain import format_finding, status_text
from onca.evidence.model import EvidenceBundle, Finding
from onca.genome import GenomeBuild
from onca.results import AnalysisResults
from onca.tools.registry import default_tools
from onca.validation_wording import PREDATES_LABELS
from tests.helpers import busy_profile, make_profile
from tests.test_cin_signatures import FakeBackend

NOT_TESTED = "calculated correctly: not tested; independent evidence: not tested"


def _run(profile, params=None) -> tuple[AnalysisResults, EvidenceBundle]:  # type: ignore[no-untyped-def]
    return run_analysis_with_evidence(
        profile, default_tools(FakeBackend()), params=params, sensitivity=False
    )


@functools.cache
def _busy() -> tuple[AnalysisResults, EvidenceBundle]:
    return _run(busy_profile())


def _finding(bundle: EvidenceBundle, finding_id: str) -> Finding:
    return next(f for f in bundle.findings if f.id == finding_id)


def _as_saved_before(
    results: AnalysisResults, bundle: EvidenceBundle
) -> tuple[AnalysisResults, EvidenceBundle]:
    """The same analysis without the labels, as an older Onca wrote it."""
    old_results = results.model_copy(
        update={
            "tool_results": {
                k: r.model_copy(update={"labels": None}) for k, r in results.tool_results.items()
            }
        }
    )
    blank = {"calculated_correctly": None, "independent_evidence": None}
    findings = [
        f.model_copy(update={"validation": f.validation.model_copy(update=blank)})
        for f in bundle.findings
    ]
    return old_results, bundle.model_copy(update={"findings": findings})


@pytest.mark.parametrize(
    ("finding_id", "words"),
    [
        ("ploidy", "calculated correctly: yes; independent evidence: disagrees (ABSOLUTE)"),
        # The finding is the doubling call, not the share of genome it is decided from.
        ("wgd", "calculated correctly: yes; independent evidence: disagrees (ABSOLUTE)"),
        ("fga", "calculated correctly: not recorded; independent evidence: agrees (Thorsson"),
        ("loh_fraction", "calculated correctly: yes; independent evidence: not tested"),
        ("arm:3p", "calculated correctly: not recorded; independent evidence: agrees (Taylor"),
    ],
)
def test_finding_reads_its_own_label(finding_id: str, words: str) -> None:
    assert status_text(_finding(_busy()[1], finding_id)).startswith(words)


def test_gene_labels_follow_the_call_type() -> None:
    g = next(g for g in gene_panel(GenomeBuild.GRCH38) if g.gene == "CCND1")
    bundle = _run(
        make_profile(
            [
                ("11", 1, g.start - 1000, 2.0, 1.0, 1.0),
                ("11", g.start - 999, g.end + 1000, 9.0, 8.0, 1.0),
                ("11", g.end + 1001, 135_000_000, 2.0, 1.0, 1.0),
                ("2", 1, 240_000_000, 3.0, 2.0, 1.0),
                ("3", 1, 190_000_000, 2.0, 1.0, 1.0),
            ]
        )
    )[1]
    assert "agrees (GISTIC), narrowly" in status_text(_finding(bundle, "gene:CCND1"))
    gained = next(f for f in bundle.findings if f.id.startswith("gene:") and f.call == "gain")
    assert status_text(gained).startswith(
        "calculated correctly: not recorded; independent evidence: not tested"
    )
    region = next(f for f in bundle.findings if f.id.startswith("region:"))
    assert "independent evidence: disagrees (ABSOLUTE)" in status_text(region)


def test_every_computed_result_has_both_labels_and_none_says_validated() -> None:
    for f in _busy()[1].findings:
        if f.status != "ok" or f.validation.method == "not_applicable":
            continue
        assert f.validation.calculated_correctly and f.validation.independent_evidence, f.id
        assert "validated" not in status_text(f), f.id


def test_custom_settings_never_read_as_a_pass() -> None:
    results, bundle = _run(busy_profile(), params={"ploidy": {"x": 1.0}})
    assert status_text(_finding(bundle, "ploidy")).startswith(NOT_TESTED)
    assert all(x.startswith(NOT_TESTED) for x in results.tool_results["ploidy"].labels or ["?"])


def test_supplied_values_carry_no_label() -> None:
    results, bundle = _run(busy_profile().model_copy(update={"purity": 0.6, "ploidy": 2.1}))
    for finding_id in ("purity", "ploidy"):
        v = _finding(bundle, finding_id).validation
        assert (v.calculated_correctly, v.independent_evidence) == (None, None)
        assert status_text(_finding(bundle, finding_id)).startswith("supplied by you")
    labels = results.tool_results["ploidy"].labels or []
    assert labels[0] == "ploidy was supplied, so neither label applies to it"
    assert labels[1].startswith("fraction of genome altered: ") and len(labels) == 2
    assert not any("Ploidy (" in x for x in report_limits(results, bundle))


def test_caveat_is_still_pointed_to() -> None:
    assert "see caveat" in status_text(_finding(_busy()[1], "ploidy"))


def test_tool_results_carry_their_labels() -> None:
    results, _ = _busy()
    assert results.tool_results["wgd"].labels == [
        "calculated correctly: yes; independent evidence: disagrees (ABSOLUTE)"
    ]
    genes = results.tool_results["gene_cn"].labels
    assert genes is not None and len(genes) == 5
    assert genes[0].startswith("amplification calls: ")


def test_limits_name_results_independent_evidence_disagrees_with() -> None:
    results, bundle = _busy()
    line = next(x for x in report_limits(results, bundle) if x.startswith("Independent evidence"))
    # "Ploidy and genome alteration" would blame the fraction altered, which agrees.
    assert "with: Ploidy (ABSOLUTE), Whole-genome doubling (ABSOLUTE), " in line
    assert "deep-deletion calls (GISTIC)" in line and "gain and loss" not in line
    ploidy = results.tool_results["ploidy"].labels or []
    assert "disagrees" in ploidy[0] and "agrees (Thorsson" in ploidy[1]
    assert results.tool_results["loh"].title not in line


def test_older_analysis_keeps_its_old_label_and_says_so() -> None:
    results, bundle = _as_saved_before(*_busy())
    f = _finding(bundle, "wgd")
    assert status_text(f).startswith("validated method")
    assert PREDATES_LABELS in format_finding(f, bundle)
    assert PREDATES_LABELS in report_limits(results, bundle)
    new_results, new_bundle = _busy()
    assert PREDATES_LABELS not in format_finding(_finding(new_bundle, "wgd"), new_bundle)
    assert PREDATES_LABELS not in report_limits(new_results, new_bundle)


def test_older_analysis_keeps_its_fingerprint() -> None:
    # A saved report is shown only while this hash matches, so absent labels must not be written.
    results, bundle = _as_saved_before(*_busy())
    text = bundle.model_dump_json()
    assert "calculated_correctly" not in text and "independent_evidence" not in text
    reloaded = EvidenceBundle.model_validate_json(text)
    assert reloaded.model_dump_json() == text
    assert evidence_sha256(reloaded) == hashlib.sha256(text.encode()).hexdigest()
    assert all("labels" not in r.model_dump() for r in results.tool_results.values())
    again = EvidenceBundle.model_validate_json(_busy()[1].model_dump_json())
    assert _finding(again, "wgd").validation == _finding(_busy()[1], "wgd").validation


def test_command_line_prints_labels_or_says_the_analysis_is_older(
    capsys: pytest.CaptureFixture[str],
) -> None:
    from onca.cli import _report

    _report(_busy()[0], show_capability=False)
    new = capsys.readouterr().out
    assert (
        "    ploidy: calculated correctly: yes; independent evidence: disagrees (ABSOLUTE)" in new
    )
    assert PREDATES_LABELS not in new
    _report(_as_saved_before(*_busy())[0], show_capability=False)
    old = capsys.readouterr().out
    assert old.count(PREDATES_LABELS) == 1 and "calculated correctly: yes" not in old


def test_older_outside_input_note_is_still_recognised() -> None:
    from onca import validation_status as vs
    from onca.type_panel_display import _reason

    short = ": input outside what the method was checked on"
    assert _reason(vs.OLD_OUTSIDE_VALIDATED_INPUT_NOTE.strip()) == short
    assert _reason(vs.OUTSIDE_VALIDATED_INPUT_NOTE.strip()) == short


def test_partly_rounded_cin_input_is_not_tested_rather_than_wrong() -> None:
    from onca.evidence.build import _finding_labels
    from onca.tools.cin_signatures import PARTLY_ROUNDED_INPUT_NOTE

    results, bundle = _busy()
    r = results.tool_results["cin_signatures"]
    f = next(f for f in bundle.findings if f.id.startswith("cin:") and f.status == "ok")
    assert _finding_labels(f, r, "computed", None)[0].startswith("no (whole-number")  # type: ignore[union-attr]
    partly = r.model_copy(update={"summary": "x" + PARTLY_ROUNDED_INPUT_NOTE})
    assert _finding_labels(f, partly, "computed", None) == (
        "not tested",
        "not tested (some copy numbers are rounded; fully rounded input failed its check)",
    )


def test_other_changed_genes_points_to_each_gene() -> None:
    others = [f for f in _busy()[1].findings if f.id.startswith("genes_other:")]
    assert others
    assert all("see each gene" in status_text(f) for f in others)
