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
        "Approximate clonal fraction: 0.62 (±0.15)",
        "It tends to read high: in checks on simulated tumours it was about 0.1 above the true "
        "value on average.",
        "Checked on simulations from Dentro et al. 2021 (CC BY 4.0).",
        "This shows whether a subclonal population is detectable in one sample. It does not "
        "give the number of clones, and it is not a measure of outlook.",
    ]
    assert sd.subclonal_lines(_results(_ev("no", clonal_fraction=1.0), True))[1].endswith(": no")
    assert sd.cli_line(_results(_ev("yes"), True)) == (
        "Subclonal evidence: yes, clonal fraction ~0.62"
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
    assert "Status: not validated" in sd.subclonal_markdown(_results(exome, True))
    assert sd.badge(_ev("yes", validated=True)) == "validated"
    assert sd.analysis_block(_results(exome, True))["badge"] == "not validated"


def test_markdown_subsection() -> None:
    md = sd.subclonal_markdown(_results(_ev("yes"), True))
    assert md.startswith("### Subclonal evidence (from 3412 SNVs; nrpcc 18)")
    assert sd.FOOTER in md


def test_cli_prints_line_after_type_panel(tmp_path: Path, monkeypatch: object) -> None:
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
    assert sd.NO_MUTATIONS in lines
    assert "TCGA" in lines[lines.index(sd.NO_MUTATIONS) - 1]


NOTE = (
    "It tends to read high: in checks on simulated tumours it was about 0.1 above the true "
    "value on average."
)
CREDIT = "Checked on simulations from Dentro et al. 2021 (CC BY 4.0)."


def test_clonal_fraction_note_and_credit_follow_the_line() -> None:
    assert sd.CLONAL_FRACTION_NOTE == NOTE and sd.CREDIT_LINE == CREDIT
    r = _results(_ev("yes"), True)
    lines = sd.subclonal_lines(r)
    i = lines.index("Approximate clonal fraction: 0.62 (±0.15)")
    assert lines[i + 1 : i + 3] == [NOTE, CREDIT]
    assert lines[-1] == sd.FOOTER
    md = sd.subclonal_markdown(r)
    assert f"- Approximate clonal fraction: 0.62 (±0.15)\n- {NOTE}\n- {CREDIT}\n" in md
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
    line = "Approximate clonal fraction: 0.62 (±0.15) (not validated)"
    assert line in sd.subclonal_lines(r)
    md = sd.subclonal_markdown(r)
    assert f"- {line}\n" in md and "- Status: validated" in md
    block = sd.analysis_block(r)
    assert block["badge"] == "validated" and block["clonal_fraction"] == line
    # Same status as the block: the block's badge labels it; the exact copy is unchanged.
    both = _ev("yes", validated=True, clonal_fraction_validated=True)
    assert "Approximate clonal fraction: 0.62 (±0.15)" in sd.subclonal_lines(_results(both, True))
    neither = _ev("yes")
    assert sd.clonal_fraction_line(neither) == "Approximate clonal fraction: 0.62 (±0.15)"
