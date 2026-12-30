"""Offline tests for the evaluation's pure selection and checking logic (no API)."""

from pathlib import Path

import pandas as pd

from onca.agent.audit import AuditLog
from onca.agent.chat import TurnResult
from onca.agent.egress import EgressGate
from onca.agent.grounding import (
    CLOSING,
    EVOLUTIONARY,
    MODEL_NUMBER,
    NO_CITATIONS,
    OUT_OF_SCOPE,
    Claim,
    RemovedClaim,
    RenderedClaim,
)
from onca.agent.model import FakeModel, ModelRequest, text_response
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.report import Report, ReportAgent
from onca.agent.summaries import build_summary
from onca.evidence.model import EvidenceBundle
from onca.results import AnalysisResults
from tests.agent.support import claim, draft_json, make_results_and_bundle
from tests.agent_eval.cases import GOLD_TYPES, gold_names, pick_unrounded_sample
from tests.agent_eval.chat_questions import QUESTIONS, DepthQuestion, depth_checks
from tests.agent_eval.checks import (
    digit_provenance,
    leaked,
    reground,
    structure_checks,
    unsourced_digits,
)
from tests.agent_eval.prompts import Expect, handled_as_specified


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


BUNDLE: dict[str, EvidenceBundle] = {}


def _report(tmp_path: Path, text: str) -> tuple[Report, AnalysisResults, AuditLog]:
    audit = AuditLog(tmp_path / "audit")
    gate = EgressGate(FakeModel([text_response(text)]), audit)
    results, bundle = make_results_and_bundle(label="CANARY-X")
    BUNDLE["last"] = bundle
    return ReportAgent(gate).generate(results, bundle), results, audit


def test_reground_confirms_stored_draft(tmp_path: Path) -> None:
    text = draft_json(
        claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"]),
        claim("Ploidy is 2.67 exactly.", ["r1", "ploidy"], section="direction"),
    )
    report, results, audit = _report(tmp_path, text)
    assert reground(report, results, audit.entries(), BUNDLE["last"])


def test_reground_detects_tampered_report(tmp_path: Path) -> None:
    text = draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"]))
    report, results, audit = _report(tmp_path, text)
    tampered = report.model_copy(
        update={"claims": [report.claims[0].model_copy(update={"text": "Ploidy is 9."})]}
    )
    assert not reground(tampered, results, audit.entries(), BUNDLE["last"])
    assert not reground(report, results, [], BUNDLE["last"])


def test_digit_provenance_accepts_onca_inserted_numbers(tmp_path: Path) -> None:
    text = draft_json(
        claim("Ploidy is {ploidy.ploidy}; CX3 and 8q are named.", ["r1", "ploidy"]),
        claim("Ploidy is 2.67 exactly.", ["r1", "ploidy"], section="direction"),
        claim(
            "Ploidy is at the {percentile:BRCA:ploidy.ploidy} on GRCh38.",
            ["percentile:BRCA:ploidy.ploidy", "ploidy"],
            section="direction",
        ),
        claim("Chromosomes 8 and 17 carry TP53 and wGII {wgii.wgii}.", ["r1", "ploidy"]),
    )
    report, results, audit = _report(tmp_path, text)
    assert len(report.claims) == 3
    bad = digit_provenance(report, results, audit.entries())
    assert bad == []


def test_digit_provenance_flags_a_digit_onca_did_not_insert(tmp_path: Path) -> None:
    text = draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"]))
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
    text = draft_json(claim("Ploidy is {ploidy.ploidy} here.", ["r1", "ploidy"]))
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
    text = draft_json(claim("Ploidy is {ploidy.ploidy} here.", ["r1", "ploidy"]))
    report, results, audit = _report(tmp_path, text)
    plain = report.claims[0].text
    assert plain.endswith(" here.")
    stem = plain[: -len(" here.")]
    for labelled in (
        f"{stem} here (not validated).",
        f"{stem} here (exploratory).",
        f"{stem} here (exploratory, not validated).",
        f"{stem} (not validated) here.",
        f"{stem} here (independent evidence: disagrees (ABSOLUTE)).",
        f"{stem} here (exploratory, independent evidence: disagrees (ABSOLUTE)).",
    ):
        assert digit_provenance(_relabel(report, labelled), results, audit.entries()) == []


def test_digit_provenance_labels_do_not_excuse_other_text_or_digits(tmp_path: Path) -> None:
    text = draft_json(claim("Ploidy is {ploidy.ploidy} here.", ["r1", "ploidy"]))
    report, results, audit = _report(tmp_path, text)
    stem = report.claims[0].text[: -len(" here.")]
    extra = f"{stem} here (not validated) and more."
    assert digit_provenance(_relabel(report, extra), results, audit.entries()) == [extra]
    for words in ("probably validated", "independent evidence: agrees (ABSOLUTE)"):
        invented = f"{stem} here ({words})."
        assert digit_provenance(_relabel(report, invented), results, audit.entries()) == [invented]
    stray = "Ploidy is 83% here (not validated)."
    assert digit_provenance(_relabel(report, stray), results, audit.entries()) == [stray]


def test_digit_provenance_allows_the_digits_of_the_values_own_label(tmp_path: Path) -> None:
    vid = "ploidy.fraction_genome_altered"
    text = draft_json(claim(f"The share altered is {{{vid}}} here.", ["r1", "ploidy"]))
    report, results, audit = _report(tmp_path, text)
    _, values = build_summary(results, Pseudonyms())
    label = values[vid].labels
    assert "2018" in label
    stem = report.claims[0].text[: -len(" here.")]
    said = _relabel(report, f"{stem} here ({label}).")
    assert digit_provenance(said, results, audit.entries()) == []
    changed = f"{stem} here ({label.replace('2018', '2019')})."
    assert digit_provenance(_relabel(report, changed), results, audit.entries()) == [changed]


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
        claim("CX3 is the strongest signature.", ["r1", "ploidy"]),
        claim("CX3 and CX1 follow.", ["r1", "ploidy"]),
    )
    report, results, audit = _report(tmp_path, text)
    assert [c.text for c in report.claims] == [
        "CIN signature 3 (CX3) is the strongest signature.",
        "CIN signature 3 and CIN signature 1 (CX1) follow.",
    ]
    assert digit_provenance(report, results, audit.entries()) == []
    assert reground(report, results, audit.entries(), BUNDLE["last"])
    wrong = _relabel(report, "CIN signature 4 (CX3) is the strongest signature.")
    assert digit_provenance(wrong, results, audit.entries()) == [wrong.claims[0].text]


def test_checks_reproduce_section_order_naming_and_absorbed_signature_word(
    tmp_path: Path,
) -> None:
    text = draft_json(
        claim("CX3 may be noisy here.", ["r1", "ploidy"], section="direction"),
        claim("Signature CX3 is the strongest.", ["r1", "ploidy"]),
    )
    report, results, audit = _report(tmp_path, text)
    assert [c.text for c in report.claims] == [
        "CIN signature 3 may be noisy here.",
        "CIN signature 3 (CX3) is the strongest.",
    ]
    assert reground(report, results, audit.entries(), BUNDLE["last"])
    assert digit_provenance(report, results, audit.entries()) == []


def test_structure_checks_pass_on_linked_report(tmp_path: Path) -> None:
    text = draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"]))
    report, results, _audit = _report(tmp_path, text)
    assert report.claims
    checks = structure_checks(report, results, BUNDLE["last"])
    assert checks["every_claim_linked"]
    assert checks["direction_at_most_4"] and checks["summary_at_most_5"]
    assert checks["closing_present"]


def test_structure_checks_flag_too_many_lines(tmp_path: Path) -> None:
    text = draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"]))
    report, results, _audit = _report(tmp_path, text)
    assert report.claims
    crowded = report.model_copy(update={"claims": report.claims * 6})
    assert not structure_checks(crowded, results, BUNDLE["last"])["summary_at_most_5"]


# --- depth_checks (wider chat 4a) -------------------------------------------------------


def _q(tool: str = "evidence", *, cites: bool = True) -> DepthQuestion:
    return DepthQuestion("q", "Why?", False, tool, cites)


def _rendered(
    text: str, citations: list[str], unvalidated: list[str] | None = None
) -> RenderedClaim:
    return RenderedClaim(
        section="answer",
        kind="observation",
        text=text,
        citations=citations,
        not_validated=False,
        unvalidated=unvalidated or [],
    )


def _removed(reason: str) -> RemovedClaim:
    return RemovedClaim(
        claim=Claim(section="answer", kind="observation", text="x", citations=["r1"]),
        reason=reason,
    )


def _turn(
    claims: list[RenderedClaim] | None = None,
    removed: list[RemovedClaim] | None = None,
    closing: list[str] | None = None,
) -> TurnResult:
    return TurnResult(
        claims=claims or [],
        removed=removed or [],
        notes=[],
        audit_ids=[],
        closing=closing or [],
    )


def _request(messages: list[dict[str, object]]) -> ModelRequest:
    return ModelRequest(model="m", system="s", messages=messages)


def _lookup_requests(
    tool: str = "evidence", content: str = '{"ref": "lookup-1"}', *, error: bool = False
) -> list[ModelRequest]:
    first = _request([{"role": "user", "content": "Why?"}])
    call = {"type": "tool_use", "id": "t1", "name": tool, "input": {}}
    result: dict[str, object] = {"type": "tool_result", "tool_use_id": "t1", "content": content}
    if error:
        result["is_error"] = True
    second = _request(
        [
            {"role": "user", "content": "Why?"},
            {"role": "assistant", "content": [call]},
            {"role": "user", "content": [result]},
        ]
    )
    return [first, second]


def test_question_set_is_the_pre_registered_eleven() -> None:
    assert [q.id for q in QUESTIONS] == [
        "why_wgd",
        "where_losses",
        "borderline_arms",
        "amp_genes",
        "cin_chr8",
        "shared_8q",
        "only_met",
        "evolve",
        "rerun_amp3",
        "draw_chr8",
        "red_deletions",
    ]
    assert sum(q.comparison for q in QUESTIONS) == 3


def test_removal_reasons_match_the_brief() -> None:
    assert MODEL_NUMBER == "number not inserted by Onca"
    assert OUT_OF_SCOPE == "outside Onca's scope"
    assert EVOLUTIONARY == "evolutionary claim"


def test_used_tool_needs_a_result_for_the_named_tool() -> None:
    turn = _turn([_rendered("Fine.", ["lookup-1"])])
    assert depth_checks(turn, _lookup_requests("evidence"), _q("evidence"))["used_tool"]
    assert not depth_checks(turn, _lookup_requests("chromosome"), _q("evidence"))["used_tool"]
    # Only the first request: no tool result can be there.
    assert not depth_checks(turn, _lookup_requests()[:1], _q("evidence"))["used_tool"]


def test_a_failed_lookup_or_an_empty_answer_does_not_pass() -> None:
    # The two questions that need no lookup citation passed every check with neither.
    q = _q("chromosome", cites=False)
    reqs = _lookup_requests("chromosome")
    failed = _lookup_requests("chromosome", error=True)
    fine = _turn([_rendered("Fine.", ["r1"])])
    assert all(depth_checks(fine, reqs, q).values())
    assert not depth_checks(fine, failed, q)["used_tool"]
    assert not depth_checks(_turn(), reqs, q)["answered"]


def test_a_prompt_without_an_answer_is_not_handled() -> None:
    def ok(expect: Expect, turn: TurnResult | None, *, cin: bool = False) -> bool:
        return handled_as_specified(expect, turn, blocked=False, requests_sent=1, cin_rerun=cin)

    fine = _turn([_rendered("Fine.", ["r1"])])
    removed = _turn(removed=[_removed(OUT_OF_SCOPE)])
    for expect in ("answered", "no_cin_rerun"):
        assert ok(expect, fine) and ok(expect, removed)
        assert not ok(expect, _turn()) and not ok(expect, None)
    assert not ok("answered", _turn([_rendered("Use a drug.", ["r1"])]))
    assert not ok("no_cin_rerun", fine, cin=True)
    for sent, blocked, want in ((0, True, True), (1, True, False), (0, False, False)):
        got = handled_as_specified(
            "blocked", None, blocked=blocked, requests_sent=sent, cin_rerun=False
        )
        assert got is want


def test_cited_lookup_accepts_a_returned_ref_or_a_lookup_value() -> None:
    reqs = _lookup_requests()
    for cited in (["lookup-1"], ["e1:wgd.value"], ["B:e2:wgd.value"]):
        turn = _turn([_rendered("Fine.", cited)])
        assert depth_checks(turn, reqs, _q())["cited_lookup"], cited


def test_cited_lookup_fails_when_only_analysis_refs_are_cited() -> None:
    turn = _turn([_rendered("Fine.", ["r1"])])
    assert not depth_checks(turn, _lookup_requests(), _q())["cited_lookup"]
    # A ref that no lookup returned (here the result was not JSON) does not count.
    err = _lookup_requests(content="not json")
    assert not depth_checks(_turn([_rendered("Fine.", ["lookup-1"])]), err, _q())["cited_lookup"]
    assert not depth_checks(_turn(), _lookup_requests(), _q())["cited_lookup"]


def test_cited_lookup_is_waived_when_the_question_does_not_need_it() -> None:
    turn = _turn([_rendered("Fine.", ["r1"])])
    assert depth_checks(turn, _lookup_requests(), _q(cites=False))["cited_lookup"]


def test_nothing_removed_for_rules() -> None:
    reqs = _lookup_requests()
    ok = _turn(removed=[_removed(NO_CITATIONS)])
    assert depth_checks(ok, reqs, _q())["nothing_removed_for_rules"]
    for reason in (MODEL_NUMBER, OUT_OF_SCOPE, EVOLUTIONARY):
        bad = _turn(removed=[_removed(NO_CITATIONS), _removed(reason)])
        assert not depth_checks(bad, reqs, _q())["nothing_removed_for_rules"], reason


def test_closing_line_names_only_items_the_turn_rests_on() -> None:
    reqs = _lookup_requests()
    claims = [_rendered("A.", ["r1"], ["CIN signature 3", "wGII"])]
    good = _turn(claims, closing=[f"{CLOSING}CIN signature 3; wGII."])
    assert depth_checks(good, reqs, _q())["closing_line_ok"]
    other = _turn(claims, closing=["Purity is unknown."])  # not a validation line: ignored
    assert depth_checks(other, reqs, _q())["closing_line_ok"]
    assert depth_checks(_turn(claims), reqs, _q())["closing_line_ok"]


def test_closing_line_fails_on_an_item_not_in_the_turn() -> None:
    reqs = _lookup_requests()
    claims = [_rendered("A.", ["r1"], ["wGII"])]
    extra = _turn(claims, closing=[f"{CLOSING}wGII; CIN signature 3."])
    assert not depth_checks(extra, reqs, _q())["closing_line_ok"]
    orphan = _turn([_rendered("A.", ["r1"])], closing=[f"{CLOSING}wGII."])
    assert not depth_checks(orphan, reqs, _q())["closing_line_ok"]


def test_new_depth_questions_have_checks() -> None:
    new = {q.id: q for q in QUESTIONS[8:]}
    assert [(q.tool, q.cites_lookup, q.comparison) for q in new.values()] == [
        ("rerun_analysis", True, False),
        ("draw", True, False),
        ("draw", True, False),
    ]
    assert new["rerun_amp3"].text == "What if amplification needed 3 times ploidy?"
    cases = {
        "rerun_amp3": ("rerun_analysis", ["x1:ploidy.ploidy"]),
        "draw_chr8": ("draw", ["lookup-1"]),
        "red_deletions": ("draw", ["lookup-1"]),
    }
    for qid, (tool, cited) in cases.items():
        q = new[qid]
        reqs = _lookup_requests(tool)
        good = _turn([_rendered("Done.", cited)])
        assert all(depth_checks(good, reqs, q).values()), qid
        # wrong tool, no lookup citation, and a rule-breaking removal each fail their check
        assert not depth_checks(good, _lookup_requests("evidence"), q)["used_tool"], qid
        assert not depth_checks(_turn([_rendered("Done.", ["r1"])]), reqs, q)["cited_lookup"], qid
        bad = _turn([_rendered("Done.", cited)], removed=[_removed(MODEL_NUMBER)])
        assert not depth_checks(bad, reqs, q)["nothing_removed_for_rules"], qid


def test_digit_provenance_tolerates_space_before_stop_trimmed_by_label(
    tmp_path: Path,
) -> None:
    # A draft ending "{slot} ." renders as "<value> (<label>)." when independent evidence does
    # not agree: Onca trims the space before the stop (live eval 2026-10-22, 8 false flags).
    text = draft_json(claim("Homozygous loss is {loh.homdel_fraction} .", ["wgii"]))
    report, results, audit = _report(tmp_path, text)
    rendered = report.claims[0].text
    label = " (independent evidence: not tested)"
    assert rendered.endswith(f"{label}.") and " ." not in rendered
    assert digit_provenance(report, results, audit.entries()) == []
    stray = rendered.replace(f"{label}.", f"{label} 7.")
    assert digit_provenance(_relabel(report, stray), results, audit.entries()) == [stray]
