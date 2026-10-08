"""Offline tests for the evaluation's pure selection and checking logic (no API)."""

from pathlib import Path

import pandas as pd

from onca.agent.audit import AuditLog
from onca.agent.egress import EgressGate
from onca.agent.model import FakeModel, text_response
from onca.agent.report import Report, ReportAgent
from onca.results import AnalysisResults
from tests.agent.support import claim, draft_json, make_results
from tests.agent_eval.cases import GOLD_TYPES, gold_names, pick_unrounded_sample
from tests.agent_eval.checks import digit_provenance, leaked, reground, unsourced_digits


def _summary() -> pd.DataFrame:
    rows = []
    for ct in GOLD_TYPES:
        for i, (wgd, qc) in enumerate(
            [("1+", "Pass"), ("1", "Pass"), ("0", "Fail"), ("0", "Pass")]
        ):
            rows.append({"name": f"{ct}-{i}", "cancer_type": ct, "WGD": wgd, "QC": qc})
    return pd.DataFrame(rows)


def test_gold_names_exact_wgd_and_qc_pass() -> None:
    picks = gold_names(_summary())
    assert len(picks) == 12
    assert [p for p in picks if p[1] == "BRCA"] == [("BRCA-1", "BRCA", 1), ("BRCA-3", "BRCA", 0)]


def test_unrounded_pick_is_qc_pass_wgd0_first_by_name() -> None:
    s = pd.DataFrame(
        [
            {"name": "TCGA-AA-0001", "cancer_type": "BRCA", "WGD": "1", "QC": "Pass"},
            {"name": "TCGA-AA-0002", "cancer_type": "BRCA", "WGD": "0", "QC": "Fail"},
            {"name": "TCGA-AA-0004", "cancer_type": "BRCA", "WGD": "0", "QC": "Pass"},
            {"name": "TCGA-AA-0003", "cancer_type": "BRCA", "WGD": "0", "QC": "Pass"},
            {"name": "TCGA-AA-0000", "cancer_type": "OV", "WGD": "0", "QC": "Pass"},
        ]
    )
    samples = ["TCGA-AA-0004", "TCGA-AA-0001", "TCGA-AA-0003", "TCGA-AA-0000"]
    assert pick_unrounded_sample(samples, s) == "TCGA-AA-0003"


def _report(tmp_path: Path, text: str) -> tuple[Report, AnalysisResults, AuditLog]:
    audit = AuditLog(tmp_path / "audit")
    gate = EgressGate(FakeModel([text_response(text)]), audit)
    results = make_results(label="CANARY-X")
    return ReportAgent(gate).generate(results), results, audit


def test_reground_confirms_stored_draft(tmp_path: Path) -> None:
    text = draft_json(
        claim("Ploidy is {ploidy.ploidy}.", ["r1"]),
        claim("Ploidy is 2.67 exactly.", ["r1"], section="genome_state"),
    )
    report, results, audit = _report(tmp_path, text)
    assert reground(report, results, audit.entries())


def test_reground_detects_tampered_report(tmp_path: Path) -> None:
    text = draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"]))
    report, results, audit = _report(tmp_path, text)
    tampered = report.model_copy(
        update={"claims": [report.claims[0].model_copy(update={"text": "Ploidy is 9."})]}
    )
    assert not reground(tampered, results, audit.entries())
    assert not reground(report, results, [])


def test_digit_provenance_accepts_onca_inserted_numbers(tmp_path: Path) -> None:
    text = draft_json(
        claim("Ploidy is {ploidy.ploidy}; CX3 and 8q are named.", ["r1"]),
        claim("Ploidy is 2.67 exactly.", ["r1"], section="genome_state"),
        claim(
            "Ploidy is at the {percentile:BRCA:ploidy.ploidy} on GRCh38.",
            ["percentile:BRCA:ploidy.ploidy"],
            section="reference_comparison",
        ),
        claim("Chromosomes 8 and 17 carry TP53 and wGII {wgii.wgii}.", ["r1"]),
    )
    report, results, audit = _report(tmp_path, text)
    assert len(report.claims) == 3
    bad = digit_provenance(report, results, audit.entries())
    assert bad == []


def test_digit_provenance_flags_a_digit_onca_did_not_insert(tmp_path: Path) -> None:
    text = draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"]))
    report, results, audit = _report(tmp_path, text)
    tampered = report.model_copy(
        update={
            "claims": [
                report.claims[0].model_copy(update={"text": report.claims[0].text + " Or 3."})
            ]
        }
    )
    assert digit_provenance(tampered, results, audit.entries()) == [tampered.claims[0].text]
    # A rendered claim that matches no stored draft claim is also flagged.
    assert digit_provenance(report, results, []) == [report.claims[0].text]


def test_digit_provenance_only_allows_values_the_claim_inserts_or_cites(tmp_path: Path) -> None:
    # The draft inserts ploidy (2.67); a rendered "83" (another value's digits) is not allowed.
    text = draft_json(claim("Ploidy is {ploidy.ploidy} here.", ["r1"]))
    report, results, audit = _report(tmp_path, text)
    swapped = report.model_copy(
        update={"claims": [report.claims[0].model_copy(update={"text": "Ploidy is 83% here."})]}
    )
    assert digit_provenance(swapped, results, audit.entries()) == ["Ploidy is 83% here."]


def _relabel(report: Report, text: str) -> Report:
    return report.model_copy(
        update={"claims": [report.claims[0].model_copy(update={"text": text})]}
    )


def test_digit_provenance_tolerates_onca_claim_labels(tmp_path: Path) -> None:
    text = draft_json(claim("Ploidy is {ploidy.ploidy} here.", ["r1"]))
    report, results, audit = _report(tmp_path, text)
    plain = report.claims[0].text
    assert plain.endswith(" here.")
    stem = plain[: -len(" here.")]
    for labelled in (
        f"{stem} here (not validated).",
        f"{stem} here (exploratory).",
        f"{stem} here (exploratory, not validated).",
        f"{stem} (not validated) here.",
    ):
        assert digit_provenance(_relabel(report, labelled), results, audit.entries()) == []


def test_digit_provenance_labels_do_not_excuse_other_text_or_digits(tmp_path: Path) -> None:
    text = draft_json(claim("Ploidy is {ploidy.ploidy} here.", ["r1"]))
    report, results, audit = _report(tmp_path, text)
    stem = report.claims[0].text[: -len(" here.")]
    extra = f"{stem} here (not validated) and more."
    assert digit_provenance(_relabel(report, extra), results, audit.entries()) == [extra]
    invented = f"{stem} here (probably validated)."
    assert digit_provenance(_relabel(report, invented), results, audit.entries()) == [invented]
    stray = "Ploidy is 83% here (not validated)."
    assert digit_provenance(_relabel(report, stray), results, audit.entries()) == [stray]


def test_leaked_scans_only_given_entries(tmp_path: Path) -> None:
    audit = AuditLog(tmp_path / "audit")
    audit.record("chat", "m", "sent", request={"messages": ["has SECRET-1 inside"]})
    audit.record("chat", "m", "sent", request={"messages": ["clean"]})
    entries = audit.entries()
    assert leaked(["SECRET-1", "", "OTHER"], entries) == ["SECRET-1"]
    assert leaked(["SECRET-1"], entries[1:]) == []


_GENES = frozenset({"TP53", "BRCA1"})


def test_unsourced_digits_rejects_out_of_range_chromosomes_and_arms() -> None:
    assert unsourced_digits("Gain on chromosome 45.", [], _GENES) == ["45"]
    assert unsourced_digits("Chromosomes 8 to 60 are gained.", [], _GENES) == ["60"]
    assert unsourced_digits("Arm 99p is lost.", [], _GENES) == ["99"]
    assert unsourced_digits("chromosome 8, 45", [], _GENES) == ["45"]


def test_unsourced_digits_allows_chromosomes_1_to_22_x_and_other_tokens() -> None:
    for text in (
        "Gain on chromosome 8.",
        "Chromosomes 8 and 17 are gained.",
        "Chromosome 22 and chromosome X.",
        "Loss of 17p and 8q, also Xp.",
        "Signature CX3 and TP53 on GRCh38 (hg19).",
    ):
        assert unsourced_digits(text, [], _GENES) == [], text
    assert unsourced_digits("Ploidy is 2.67 here.", ["2.67"], _GENES) == []


def test_unsourced_digits_allows_cin_signature_names() -> None:
    assert unsourced_digits("CIN signature 3 (CX3) is strongest.", [], frozenset()) == []
    assert unsourced_digits("CIN signature 3 and CIN signature 14.", [], frozenset()) == []
    assert unsourced_digits("CIN signature 345 is invented.", [], frozenset()) == ["345"]
    assert unsourced_digits("Signature 3 is not a name Onca writes.", [], frozenset()) == ["3"]


def test_digit_provenance_accepts_cin_signature_names(tmp_path: Path) -> None:
    text = draft_json(
        claim("CX3 is the strongest signature.", ["r1"]),
        claim("CX3 and CX1 follow.", ["r1"]),
    )
    report, results, audit = _report(tmp_path, text)
    assert [c.text for c in report.claims] == [
        "CIN signature 3 (CX3) is the strongest signature.",
        "CIN signature 3 and CIN signature 1 (CX1) follow.",
    ]
    assert digit_provenance(report, results, audit.entries()) == []
    assert reground(report, results, audit.entries())
    wrong = _relabel(report, "CIN signature 4 (CX3) is the strongest signature.")
    assert digit_provenance(wrong, results, audit.entries()) == [wrong.claims[0].text]


def test_checks_reproduce_section_order_naming_and_absorbed_signature_word(
    tmp_path: Path,
) -> None:
    text = draft_json(
        claim("CX3 may be noisy here.", ["r1"], section="caveats"),
        claim("Signature CX3 is the strongest.", ["r1"]),
    )
    report, results, audit = _report(tmp_path, text)
    assert [c.text for c in report.claims] == [
        "CIN signature 3 may be noisy here.",
        "CIN signature 3 (CX3) is the strongest.",
    ]
    assert reground(report, results, audit.entries())
    assert digit_provenance(report, results, audit.entries()) == []
