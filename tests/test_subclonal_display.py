"""Subclonal evidence wording on every surface (exact copy from the plan's constraints)."""

from __future__ import annotations

import re
from pathlib import Path

from typer.testing import CliRunner

from onca import subclonal_display as sd
from onca.cli import app
from onca.results import AnalysisResults
from onca.subclonal import evidence as ev
from onca.subclonal.evidence import SubclonalEvidence

runner = CliRunner()
COUNT = re.compile(r"\b(\d+|one|two|three)\s+(sub)?clones?\b", re.IGNORECASE)
CUTOFFS: dict[str, float | str] = {
    "status": "provisional",
    "min_snvs": 100,
    "min_nrpcc": 10,
    "cluster_share": 0.05,
    "clonal_fraction_uncertainty": 0.15,
}


def _ev(answer: str = "yes", **kw: object) -> SubclonalEvidence:
    base: dict[str, object] = {
        "answer": answer,
        "reasons": [],
        "clonal_fraction": 0.62 if answer != "not_enough_data" else None,
        "uncertainty": 0.15 if answer != "not_enough_data" else None,
        "n_snvs": 3412,
        "nrpcc": 18.2,
        "purity_used": 0.6,
        "purity_source": "caller",
        "assay": "wgs",
        "snv_ccfs": [0.5, 0.95, 1.0],
        "pyclone_version": "0.13",
        "cutoffs": CUTOFFS,
        "validated": False,
        "qc_flags": [],
    }
    return SubclonalEvidence(**(base | kw))  # type: ignore[arg-type]


def _results(subclonal: SubclonalEvidence | None, given: bool | None) -> AnalysisResults:
    from tests.test_analysis_subclonal import _analyse

    results, _ = _analyse(None)
    return results.model_copy(update={"subclonal": subclonal, "mutations_given": given})


def test_lines_yes_exact_copy() -> None:
    assert sd.subclonal_lines(_results(_ev("yes"), True)) == [
        "Subclonal evidence (from 3412 SNVs; nrpcc 18)",
        "Evidence of a subclonal population: yes",
        "Approximate clonal fraction: 0.62",
        "It tends to read high: in checks on simulated tumours it was about 0.1 above the true "
        "value on average.",
        "Checked on simulations from Dentro et al. 2021 (CC BY 4.0).",
        "This shows whether a subclonal population is detectable in one sample. It does not "
        "give the number of clones, and it is not a measure of outlook.",
    ]
    assert sd.subclonal_lines(_results(_ev("no", clonal_fraction=1.0), True))[1].endswith(": no")
    assert sd.cli_line(_results(_ev("yes"), True)) == (
        "Subclonal evidence: yes, clonal fraction ~0.62 (not validated)"
    )


def test_lines_refusal_each_reason() -> None:
    reasons = [
        ev.REASON_QC,
        ev.REASON_NO_PURITY,
        ev.reason_few_snvs(40, 100),
        ev.reason_low_depth(4.0, 10),
        ev.REASON_COLLAPSE,
        ev.REASON_NOT_INSTALLED,
        ev.reason_fit_failed("boom"),
    ]
    for reason in reasons:
        r = _results(_ev("not_enough_data", reasons=[reason], snv_ccfs=[]), True)
        assert sd.subclonal_lines(r) == ["Subclonal evidence: not enough data", reason]
        assert sd.cli_line(r) == "Subclonal evidence: not enough data"
    assert ev.reason_few_snvs(40, 100) == "Too few SNVs to judge (40; needs 100 or more)."
    assert ev.reason_low_depth(4.0, 10) == (
        "Read depth is too low to judge (nrpcc 4; needs 10 or more)."
    )


def test_lines_no_mutations() -> None:
    r = _results(None, False)
    expected = "Subclonal evidence: add a mutation file (MAF or VCF) to see this."
    assert sd.subclonal_lines(r) == [expected]
    assert sd.cli_line(r) == expected


def test_lines_old_analysis() -> None:
    r = _results(None, None)
    expected = "Subclonal evidence: not available for analyses saved before this feature."
    assert sd.subclonal_lines(r) == [expected]
    assert sd.cli_line(r) == expected


def test_old_and_none_told_apart_after_a_real_run() -> None:
    from tests.test_analysis_subclonal import _analyse

    results, _ = _analyse(None)
    assert results.mutations_given is False and sd.state(results) == "no_mutations"


def test_never_mentions_count() -> None:
    results = [
        _results(_ev("yes"), True),
        _results(_ev("no"), True),
        _results(_ev("not_enough_data", reasons=[ev.REASON_COLLAPSE]), True),
        _results(None, False),
        _results(None, None),
    ]
    for r in results:
        text = "\n".join([*sd.subclonal_lines(r), sd.cli_line(r), sd.subclonal_markdown(r)])
        assert COUNT.search(text) is None
        assert "associated with" not in text and "prognos" not in text.lower()


def test_badge_not_validated_for_exome() -> None:
    exome = _ev("yes", assay="exome", validated=False, qc_flags=["input_outside_validation"])
    assert sd.badge(exome) == "not validated"
    assert "Status (presence): not validated" in sd.subclonal_markdown(_results(exome, True))
    assert sd.badge(_ev("yes", validated=True)) == "validated"
    assert sd.analysis_block(_results(exome, True))["badge"] == "not validated"


def test_markdown_subsection() -> None:
    md = sd.subclonal_markdown(_results(_ev("yes"), True))
    assert md.startswith("### Subclonal evidence (from 3412 SNVs; nrpcc 18)")
    assert sd.FOOTER in md


def test_cli_prints_no_subclonal_line_without_mutation_file(
    tmp_path: Path, monkeypatch: object
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))  # type: ignore[attr-defined]
    seg = tmp_path / "t.tsv"
    rows = ["chromosome\tstart\tend\ttotal_cn", "1\t1\t248956422\t2", "2\t1\t242193529\t3"]
    seg.write_text("\n".join(rows) + "\n")
    result = runner.invoke(
        app,
        [
            "analyse",
            str(seg),
            "--build",
            "hg38",
            "--cancer-type",
            "BRCA",
            "--out",
            str(tmp_path / "o"),
        ],
    )
    assert result.exit_code == 0, result.output
    lines = result.output.splitlines()
    assert sd.NO_MUTATIONS not in lines
    assert not any(line.startswith("Subclonal evidence") for line in lines)


NOTE = (
    "It tends to read high: in checks on simulated tumours it was about 0.1 above the true "
    "value on average."
)
CREDIT = "Checked on simulations from Dentro et al. 2021 (CC BY 4.0)."


def test_clonal_fraction_note_and_credit_follow_the_line() -> None:
    assert sd.CLONAL_FRACTION_NOTE == NOTE and sd.CREDIT_LINE == CREDIT
    r = _results(_ev("yes"), True)
    lines = sd.subclonal_lines(r)
    i = lines.index("Approximate clonal fraction: 0.62")
    assert lines[i + 1 : i + 3] == [NOTE, CREDIT]
    assert lines[-1] == sd.FOOTER
    md = sd.subclonal_markdown(r)
    assert f"- Approximate clonal fraction: 0.62\n- {NOTE}\n- {CREDIT}\n" in md
    block = sd.analysis_block(r)
    assert block["clonal_fraction_notes"] == [NOTE, CREDIT]
    assert sd.cli_notes(r) == [NOTE, CREDIT]


def test_no_note_without_a_clonal_fraction() -> None:
    for r in (
        _results(_ev("not_enough_data", reasons=[ev.REASON_COLLAPSE], snv_ccfs=[]), True),
        _results(None, False),
        _results(None, None),
    ):
        text = " ".join([*sd.subclonal_lines(r), sd.subclonal_markdown(r), sd.cli_line(r)])
        assert NOTE not in text and "Dentro" not in text
        assert sd.cli_notes(r) == []
        assert not sd.analysis_block(r).get("clonal_fraction_notes")


def test_note_not_in_chat() -> None:
    from onca.agent.pseudonyms import Pseudonyms
    from onca.agent.summaries import build_summary

    summary, _ = build_summary(_results(_ev("yes"), True), Pseudonyms())
    sent = summary.model_dump_json()
    assert "tends to read high" not in sent and "Dentro" not in sent


def test_clonal_fraction_labelled_by_its_own_flag() -> None:
    # Presence validated, clonal fraction not: presence badge "validated", the fraction line
    # labelled "not validated" on every surface that labels it.
    e = _ev("yes", validated=True, clonal_fraction_validated=False)
    r = _results(e, True)
    assert sd.badge(e) == "validated" and sd.clonal_fraction_badge(e) == "not validated"
    line = "Approximate clonal fraction: 0.62 (not validated)"
    assert line in sd.subclonal_lines(r)
    md = sd.subclonal_markdown(r)
    assert f"- {line}\n" in md and "- Status (presence): validated" in md
    block = sd.analysis_block(r)
    assert block["badge"] == "validated" and block["clonal_fraction"] == line
    # Same status as the block: the block's badge labels it. The ± shows only once validated.
    both = _ev("yes", validated=True, clonal_fraction_validated=True)
    assert "Approximate clonal fraction: 0.62 (±0.15)" in sd.subclonal_lines(_results(both, True))
    neither = _ev("yes")
    assert sd.clonal_fraction_line(neither) == "Approximate clonal fraction: 0.62"


def test_clonal_fraction_spread_only_once_validated() -> None:
    assert sd.clonal_fraction_text(_ev("yes")) == "0.62"
    assert sd.clonal_fraction_text(_ev("yes", clonal_fraction_validated=True)) == "0.62 (±0.15)"


def test_cli_line_labels_the_clonal_fraction() -> None:
    line = sd.cli_line(_results(_ev("yes"), True))
    assert line == "Subclonal evidence: yes, clonal fraction ~0.62 (not validated)"
    both = _ev("yes", validated=True, clonal_fraction_validated=True)
    assert sd.cli_line(_results(both, True)) == "Subclonal evidence: yes, clonal fraction ~0.62"


def test_not_recomputed_state() -> None:
    assert sd.NOT_RECOMPUTED == (
        "Subclonal evidence: not recomputed in this re-analysis. Run a new analysis with the "
        "mutation file to see it."
    )
    r = _results(None, True)
    assert sd.state(r) == "not_recomputed"
    assert sd.subclonal_lines(r) == [sd.NOT_RECOMPUTED]
    assert sd.cli_line(r) == sd.NOT_RECOMPUTED
    assert sd.NOT_RECOMPUTED in sd.subclonal_markdown(r)
    assert sd.state(_results(None, False)) == "no_mutations"


def test_markdown_heading_not_repeated_without_evidence() -> None:
    for r in (_results(None, False), _results(None, None), _results(None, True)):
        md = sd.subclonal_markdown(r)
        assert md.startswith(f"### {sd.SECTION_HEADING}: ")
        assert md.count(sd.SECTION_HEADING) == 1


def test_reason_and_caption_literals() -> None:
    assert ev.REASON_QC == "Input quality fails, so this cannot be judged."
    assert ev.REASON_NO_PURITY == (
        "No tumour purity was given or found, so allele fractions cannot be converted."
    )
    assert ev.REASON_COLLAPSE == "The fit could not separate a clonal group."
    assert ev.REASON_NOT_INSTALLED == "PyClone-VI is not installed, so this was not run."
    assert sd.HISTOGRAM_CAPTION == (
        "Cancer-cell fraction of each SNV (display only, not a validated output). "
        "Line at 0.9: clonal."
    )


def test_no_clone_count_in_browser_block() -> None:
    for e in (_ev("yes"), _ev("no"), _ev("not_enough_data", reasons=[ev.REASON_COLLAPSE])):
        block = sd.analysis_block(_results(e, True))
        assert COUNT.search(repr(block)) is None


LOW_OVERLAP = (
    "Fewer than half of the SNVs fall inside the copy-number segments; check that both files "
    "are from the same tumour and genome build."
)


def test_low_overlap_is_said_beside_the_answer() -> None:
    # EVO-8: the flag was set but no surface showed it with the answer.
    from onca.findings_display import _subclonal_entry

    for e in (
        _ev("yes", qc_flags=["low_snv_overlap"]),
        _ev("not_enough_data", reasons=[ev.REASON_COLLAPSE], qc_flags=["low_snv_overlap"]),
    ):
        r = _results(e, True)
        assert LOW_OVERLAP in sd.subclonal_lines(r)
        assert f"- {LOW_OVERLAP}\n" in sd.subclonal_markdown(r)
        assert sd.analysis_block(r)["cautions"] == [LOW_OVERLAP]
        entry = _subclonal_entry(r)
        assert entry is not None and LOW_OVERLAP in entry.evidence
    plain = _results(_ev("yes"), True)
    assert LOW_OVERLAP not in sd.subclonal_lines(plain)
    assert sd.analysis_block(plain)["cautions"] == []


def test_refused_answer_has_no_validation_status() -> None:
    # EVO-9: "not enough data" is not a validated finding; the browser shows no badge either.
    from onca.findings_display import _subclonal_entry

    refused = _ev("not_enough_data", reasons=[ev.REASON_COLLAPSE], validated=True)
    entry = _subclonal_entry(_results(refused, True))
    assert entry is not None and entry.status == ""
    answered = _subclonal_entry(_results(_ev("yes", validated=True), True))
    assert answered is not None and answered.status.startswith("presence validated")
