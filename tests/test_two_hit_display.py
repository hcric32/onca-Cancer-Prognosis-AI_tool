"""Two-hit wording on every surface (exact copy from design section 8)."""

from __future__ import annotations

from typing import Any, get_args

import pytest

from onca import two_hit_display as td
from onca import validation_status as vs
from onca.agent.grounding import POLICY
from onca.analysis import CUSTOM_PARAMS_FLAG
from onca.annotation import gene_panel
from onca.ingest.annotated import AnnotatedMutation
from onca.qc import QCCheck
from onca.results import AnalysisResults
from onca.subclonal_display import LOW_OVERLAP
from onca.tools.base import INPUT_OUTSIDE_VALIDATION
from onca.two_hit.model import Answer, CantTell, GeneTwoHit, MutationEvent, TwoHitBlock
from tests.helpers import patch_validated
from tests.test_subclonal_display import _ev, _results

FIXED = [
    "Inherited mutations are usually not in a tumour mutation file, and gene silencing is not "
    "checked, so 'one hit' does not mean the other copy works.",
    "Small deletions, rearrangements and poorly covered regions can be missed.",
    "Onca checks 1 tumour suppressors in its panel, not every known one.",
    "'Likely' means that no copy of part of the gene was detected, or that a copy is lost and a "
    "mutation expected or labelled as damaging, or labelled as a hotspot, was found. It does not "
    "prove that no working copy remains.",
    "For some tumour suppressors one altered copy can matter; Onca does not judge this.",
    "A gene listed here is not shown to have driven this tumour. One large deletion can remove "
    "several neighbouring genes, and a tumour with many mutations can have hits by chance.",
    "'Two hits' rests on Onca's deep-deletion call, which did not pass its check against GISTIC. "
    "'Two hits, likely' did not pass all of its checks: too few TCGA tumours with a damaging "
    "mutation in one well-known gene got this answer. The other answers carry no label; that does "
    "not mean that they passed a check.",
    td.NARROW,
    "Onca cannot assess diagnosis, prognosis or treatment from this.",
]
CLINVAR = (
    "ClinVar labels come from your file. In files made with older annotation software, a label "
    "can belong to a different change at the same position."
)


def _row(**kw: Any) -> AnnotatedMutation:
    base: dict[str, Any] = {
        "gene": "TP53",
        "file_symbol": "TP53",
        "chromosome": "17",
        "position": 7_670_000,
        "end": 7_670_000,
        "classification": "Nonsense_Mutation",
        "protein_change": "p.R213*",
        "label": "breaking",
        "clinvar": None,
        "sift": None,
        "polyphen": None,
        "ref_count": 20,
        "alt_count": 80,
    }
    return AnnotatedMutation(**(base | kw))


def _event(*rows: AnnotatedMutation, **kw: Any) -> MutationEvent:
    base: dict[str, Any] = {
        "rows": list(rows) or [_row()],
        "counted": True,
        "in_loh": True,
        "mutated_share": 0.98,
        "mutated_share_high": 1.05,
        "mutated_share_low": 0.88,
    }
    return MutationEvent(**(base | kw))


def _gene(answer: str = "likely", gene: str = "TP53", **kw: Any) -> GeneTwoHit:
    base: dict[str, Any] = {
        "gene": gene,
        "answer": answer,
        "reason": None,
        "copy_state": "copy_lost",
        "loh_whole_gene": True if kw.get("copy_state", "copy_lost") == "copy_lost" else None,
        "copies_left": 2.0,
        "segment_ids": ["seg00012"],
        "segment_cn": [(2.0, 0.0)],
        "events": [_event()] if answer == "likely" else [],
        "filtered_hit": False,
        "unreadable_mutation": False,
    }
    return GeneTwoHit(**(base | kw))


def _with(
    *genes: GeneTwoHit,
    assay: str = "exome",
    state: str = "with_mutations",
    file_reason: str | None = None,
    source_format: str = "ascat",
) -> Any:
    if state == "without_mutations" and file_reason is None:
        file_reason = "no_mutation_file"
    block = TwoHitBlock(
        state=state,  # type: ignore[arg-type]
        assay=assay,  # type: ignore[arg-type]
        file_reason=file_reason,  # type: ignore[arg-type]
        genes=list(genes),
    )
    return _results(None, True).model_copy(
        update={"two_hit": block, "source_format": source_format}
    )


def _md(*genes: GeneTwoHit, **kw: Any) -> str:
    return td.two_hit_markdown(_with(*genes, **kw))


def _entries(results: AnalysisResults) -> list[Any]:
    view: Any = td.block_view(results)
    return [g for group in [*view["groups"], *view["folded"]] for g in group["genes"]]


def _one_of_each() -> list[GeneTwoHit]:
    lone = _event(in_loh=False, mutated_share=None, mutated_share_high=None)
    unsure = _event(_row(label="uncertain", classification="Missense_Mutation"), counted=False)
    return [
        _gene("two_hits", "CDKN2A", copy_state="deleted", copies_left=0.1, segment_cn=[(0.1, 0.0)]),
        _gene("likely"),
        _gene("possible", "APC", copy_state="no_copy_lost", events=[lone, lone]),
        _gene("uncertain", "PTEN", events=[unsure]),
        _gene("cant_tell", "BAP1", reason="copy_number_unknown", copy_state="unknown"),
        _gene("one_hit", "RB1"),
        _gene("no_hit", "NF1", copy_state="no_copy_lost"),
    ]


def test_fixed_sentences_word_for_word() -> None:
    md = _md(_gene())
    for sentence in FIXED:
        assert f"- {sentence}\n" in md
    assert "checks 7 tumour suppressors" in _md(*_one_of_each())


def test_clinvar_sentence_only_when_a_clinvar_label_decided() -> None:
    labelled = _event(_row(label="clinvar", clinvar="Pathogenic"))
    assert CLINVAR in _md(_gene(events=[labelled]))
    assert CLINVAR not in _md(_gene())
    assert CLINVAR not in _md(_gene(events=[labelled, _event()]))  # decided without it
    assert CLINVAR not in _md(_gene(events=[_event(_row(label="hotspot"))]))
    deleted = _gene("two_hits", copy_state="deleted", events=[labelled])
    assert CLINVAR not in _md(deleted)
    on_x = _gene("cant_tell", "KDM6A", reason="chromosome_x", events=[labelled])
    assert CLINVAR not in _md(on_x)
    one = _gene("one_hit", copy_state="no_copy_lost", events=[labelled])
    assert CLINVAR in _md(one)
    # A breaking change that ClinVar calls benign is uncertain because of the label.
    benign = _event(_row(label="uncertain", clinvar="Benign"), counted=False)
    assert CLINVAR in _md(_gene("uncertain", events=[benign]))


def test_shipped_status_entry() -> None:
    entry = vs.load_validation_status()["two_hit.likely"]
    assert entry.validated is False and entry.evidence.startswith("check H2 FAILED")
    assert td.answer_status(_gene(), "exome") == "not validated"


def test_two_hits_is_never_validated(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_validated(monkeypatch, "two_hit.likely", "gene_cn.deep_deletion")
    g = _gene("two_hits", copy_state="deleted", copies_left=0.0, events=[_event()])
    assert td.answer_status(g, "exome") == "not validated"


def _one_copy(gene: str = "TP53", **kw: Any) -> GeneTwoHit:
    return _gene(gene=gene, **({"copies_left": 1.0, "segment_cn": [(1.0, 0.0)]} | kw))


def test_validated_for_the_one_case_that_passed() -> None:
    assert td.answer_status(_one_copy(), "wgs") == "validated"
    untested = _event(mutated_share=None, mutated_share_high=None, mutated_share_low=None)
    for gene, assay in (
        (_one_copy(), "exome"),
        (_one_copy(), "panel"),
        (_one_copy(), "not_stated"),
        (_one_copy("RB1"), "wgs"),
        (_gene(), "wgs"),  # two copies left
        (_one_copy(segment_cn=[(1.0, 0.0), (2.0, 0.0)]), "wgs"),
        (_one_copy(copy_state="partly_deleted"), "wgs"),
        (_one_copy(events=[untested]), "wgs"),
        (_one_copy(events=[_event(_row(label="clinvar_and_hotspot"))]), "wgs"),
    ):
        assert td.answer_status(gene, assay) == "not validated"
    assert td.answer_status(_one_copy(), "wgs", outside=True) == "not validated"
    assert _entries(_with(_one_copy(), assay="wgs"))[0]["is_supported"]
    assert td.NARROW_SHORT in td.cli_line(_with(_one_copy(), assay="wgs"))
    assert td.NARROW_SHORT not in td.cli_line(_with(_one_copy()))
    other = _with(_one_copy(), assay="wgs", source_format="generic")
    assert not _entries(other)[0]["is_supported"]


def test_likely_validated_only_for_exome(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_validated(monkeypatch, "two_hit.likely")
    assert td.answer_status(_gene(), "exome") == "validated"
    for assay in ("wgs", "panel", "not_stated"):
        assert td.answer_status(_gene(), assay) == "not validated"
    for label in ("hotspot", "clinvar", "clinvar_and_hotspot"):
        g = _gene(events=[_event(_row(label=label))])
        assert td.answer_status(g, "exome") == "not validated"
    both = _gene(events=[_event(_row(label="clinvar_and_hotspot"), _row())])
    assert td.answer_status(both, "exome") == "validated"  # the breaking row decides
    assert td.answer_status(_gene(copy_state="partly_deleted"), "exome") == "not validated"
    untested = _event(mutated_share=None, mutated_share_high=None, mutated_share_low=None)
    assert td.answer_status(_gene(events=[untested]), "exome") == "not validated"
    # A breaking change that decided nothing does not lend its status to a hotspot.
    for idle in (_event(in_loh=False), _event(mutated_share=0.4, mutated_share_high=0.5)):
        g = _gene(events=[_event(_row(label="hotspot")), idle])
        assert td.answer_status(g, "exome") == "not validated"


@pytest.mark.parametrize("flag", [CUSTOM_PARAMS_FLAG, INPUT_OUTSIDE_VALIDATION])
def test_usual_limits_stop_validated(monkeypatch: pytest.MonkeyPatch, flag: str) -> None:
    patch_validated(monkeypatch, "two_hit.likely")
    r = _with(_gene())
    assert _entries(r)[0]["is_supported"]
    tool = r.tool_results["gene_cn"]
    flagged = tool.model_copy(update={"qc_flags": [*tool.qc_flags, flag]})
    r = r.model_copy(update={"tool_results": {**r.tool_results, "gene_cn": flagged}})
    assert not _entries(r)[0]["is_supported"]
    assert td.cli_line(r).count("likely 1 (independent evidence: not tested (") == 1


def test_other_answers_have_no_badge() -> None:
    for g in _one_of_each()[2:]:
        assert td.answer_status(g, "exome") == ""


def test_loh_line_gives_copies_left() -> None:
    line = "One parental copy lost; 2 copies of the other remain; no counted mutation found."
    assert line in _entries(_with(_gene("one_hit")))[0]["evidence"]
    assert line in _md(_gene("one_hit"))
    mixed = _entries(_with(_gene("one_hit", copies_left=2.4567)))[0]["evidence"][0]
    assert "copy lost; total copy number 2.46; no counted mutation found." in mixed
    single = _entries(_with(_gene("one_hit", copies_left=1.0)))[0]["evidence"][0]
    assert "; 1 copy of the other remains;" in single


def test_no_claim_about_mutations_when_none_could_be_read() -> None:
    g = _gene("cant_tell", reason="no_mutation_file")
    text = " ".join(_entries(_with(g, state="without_mutations"))[0]["evidence"])
    assert "At least one hit" in text and "no counted mutation" not in text


def test_untested_share_is_said() -> None:
    g = _gene(events=[_event(mutated_share=None, mutated_share_high=None)])
    assert "Not tested: whether every remaining copy is mutated" in _md(g)
    assert "Not tested" not in _md(_gene())


def _share_line(share: float, low: float, high: float) -> str:
    e = _event(mutated_share=share, mutated_share_low=low, mutated_share_high=high)
    return str(_entries(_with(_gene(events=[e])))[0]["evidence"][-1])


def test_share_line_gives_the_range() -> None:
    start = (
        "Averaged over the tumour cells, and using the purity given, the reads fit a mutation on "
        "about "
    )
    rest = " of the remaining copies (95% range "
    assert _share_line(0.9, 0.8, 0.95) == f"{start}90%{rest}80% to 95%); some may be normal."
    assert _share_line(0.7, 0.6, 0.76) == f"{start}70%{rest}60% to 76%); some may be normal."
    assert _share_line(0.4, 0.3, 0.5) == f"{start}40%{rest}30% to 50%); some appear to be normal."
    assert _share_line(0.98, 0.88, 1.05) == f"{start}98%{rest}88% to over 100%)."
    assert _share_line(0.6, 0.2, 1.1) == (
        f"{start}60%{rest}20% to over 100%); there are too few reads to rule out every copy."
    )


def test_share_above_all_copies_says_what_may_be_wrong() -> None:
    assert _share_line(1.3, 1.1, 1.5) == (
        "The reads show at least as much mutation as expected if every remaining copy were "
        "mutated (estimate 130%). An estimate far above 100% suggests that the purity or copy "
        "number is wrong, or that the mutation is inherited."
    )


@pytest.mark.parametrize("answer", get_args(Answer))
def test_filtered_hit_is_said(answer: str) -> None:
    reason = "copy_number_unknown" if answer == "cant_tell" else None
    r = _with(_gene(answer, reason=reason, filtered_hit=True, unreadable_mutation=True))
    assert {td.FILTERED, td.UNREADABLE} <= set(_entries(r)[0]["evidence"])
    lines = [ln for ln in td.two_hit_markdown(r).splitlines() if "TP53" in ln]
    assert any(td.FILTERED in ln and td.UNREADABLE in ln for ln in lines)


def test_every_cant_tell_reason_has_its_own_group() -> None:
    reasons = get_args(CantTell)
    genes = [_gene("cant_tell", f"G{i}", reason=r) for i, r in enumerate(reasons)]
    view: Any = td.block_view(_with(*genes))
    groups = [f for f in view["folded"] if f["answer"] == "cant_tell"]
    assert [f["reason"] for f in groups] == list(reasons)
    assert len({f["line"] for f in groups}) == len(reasons)


def test_x_gene_is_never_worded_as_a_loss() -> None:
    lost = _gene("cant_tell", "KDM6A", reason="chromosome_x", copies_left=1.0, events=[_event()])
    text = " ".join(_entries(_with(lost))[0]["evidence"])
    assert "lost" not in text and "remaining" not in text and "Nonsense mutation" in text
    gone = _gene("cant_tell", "KDM6A", reason="chromosome_x", copy_state="deleted", copies_left=0)
    assert _entries(_with(gone))[0]["evidence"] == [
        "No copy of the gene detected (deletion calls failed their check); lowest copy number 0."
    ]


def test_not_stated_assay_caution() -> None:
    assert td.NOT_STATED in _md(_gene(), assay="not_stated")
    assert td.NOT_STATED not in _md(_gene(), assay="exome")


def test_low_overlap_caution_shown(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_validated(monkeypatch, "two_hit.likely")
    r = _with(_gene()).model_copy(update={"subclonal": _ev("yes", qc_flags=["low_snv_overlap"])})
    assert LOW_OVERLAP in td.two_hit_markdown(r)
    assert not _entries(r)[0]["is_supported"]
    assert LOW_OVERLAP not in _md(_gene())


def test_quality_warnings_shown() -> None:
    r = _with(_gene())
    assert r.qc is not None
    check = r.qc.checks[0].model_copy(update={"status": "warning", "sentence": "Look here."})
    assert isinstance(check, QCCheck)
    r = r.model_copy(update={"qc": r.qc.model_copy(update={"checks": [check]})})
    assert "- Look here.\n" in td.two_hit_markdown(r)


def test_long_list_folds() -> None:
    def view(n: int) -> Any:
        genes = [_gene("possible", f"G{i}", filtered_hit=i == 3) for i in range(n)]
        return td.block_view(_with(*genes))["groups"], _md(*genes)

    (group,), md = view(25)
    assert group["is_folded"] is False and "Detail:" in md
    (group,), md = view(26)
    assert group["is_folded"] is True and len(group["genes"]) == 26
    assert "Detail:" not in md and "G25" in md
    assert f"G3: {td.FILTERED}" in md


def test_old_and_not_recomputed_never_say_no_hit() -> None:
    old = _results(None, None).model_copy(update={"two_hit": None})
    for r, line in (
        (old, td.NOT_AVAILABLE_OLD),
        (_with(state="not_recomputed"), td.NOT_RECOMPUTED),
    ):
        assert td.block_view(r)["lines"] == [line] and td.cli_line(r) == line
        assert line.endswith("; run a new analysis to see it.")
        md = td.two_hit_markdown(r)
        assert line in md and "no hit" not in (md + td.cli_line(r)).lower()


def test_without_file_asks_for_a_maf() -> None:
    g = _gene("two_hits", "CDKN2A", copy_state="deleted", copies_left=0.0)
    r = _with(g, state="without_mutations")
    assert "add an annotated MAF to check the other genes" in td.two_hit_markdown(r)
    assert "CDKN2A" in td.two_hit_markdown(r)
    # The block says why, even when no gene does.
    r = _with(g, state="without_mutations", file_reason="no_passing_rows")
    assert td.NO_PASSING_ROWS in td.two_hit_markdown(r) and td.NO_FILE not in td.cli_line(r)
    r = _with(g, state="without_mutations", file_reason="vcf")
    assert "add an annotated MAF" in td.cli_line(r)
    assert "annotated MAF" not in _md(g)


def test_detail_holds_segments_and_positions_apart_from_evidence() -> None:
    e = _entries(_with(_gene()))[0]
    span = next(g for g in gene_panel(_results(None, True).build) if g.gene == "TP53")
    detail, evidence = " ".join(e["detail"]), " ".join(e["evidence"])
    assert "seg00012 (total 2, minor 0)" in detail
    assert "Lowest copy number where a copy is lost: 2" in detail
    assert "7,670,000" in detail and f"{span.start:,}" in detail
    assert "seg00012" not in evidence and "7,670,000" not in evidence
    assert "p.R213*" in evidence and "80 of 100 reads" in evidence


def test_file_text_is_escaped_in_markdown_only() -> None:
    nasty = "[x](http://e.com)\n# <b>`p`</b>|*"
    row = _row(label="clinvar", clinvar=nasty, protein_change=nasty, classification=nasty)
    r = _with(_gene(events=[_event(row)]))
    md = td.two_hit_markdown(r)
    assert "[x]" not in md and "<b>" not in md and "\n#  " not in md and "://" not in md
    assert r"\[x\](http:\//e.com) \# \<b\>" in md
    evidence = " ".join(_entries(r)[0]["evidence"])
    assert "[x](http://e.com) # <b>" in evidence and "\n" not in evidence


def test_no_policy_words() -> None:
    genes = _one_of_each()
    genes += [_gene("cant_tell", f"G{i}", reason=r) for i, r in enumerate(get_args(CantTell))]
    genes += [_gene("no_hit", "SMAD4", filtered_hit=True, unreadable_mutation=True)]
    genes += [_gene(events=[_event(_row(label=x))]) for x in ("clinvar", "hotspot")]
    for state in ("with_mutations", "without_mutations", "not_recomputed"):
        r = _with(*genes, state=state, assay="not_stated")
        for line in [*td.two_hit_markdown(r).splitlines(), td.cli_line(r)]:
            if FIXED[-1] not in line:
                line = line.replace(td.BENIGN_OR_CONFLICTING, "")  # names the ClinVar label
                assert POLICY.search(line) is None, line
    assert POLICY.search(td.NOT_AVAILABLE_OLD) is None


def test_cli_line_counts_every_answer() -> None:
    assert td.cli_line(_with(*_one_of_each())) == (
        "Tumour suppressor check: two hits 1 (independent evidence: disagrees (GISTIC)); "
        "two hits, likely 1 (independent evidence: disagrees (TP53 in TCGA exomes)); "
        "possible 1; uncertain 1; can't tell 1; one hit 1; "
        "no hit found 1"
    )


def test_partly_loh_gene() -> None:
    g = _gene(
        "one_hit",
        loh_whole_gene=False,
        copies_left=3.0,
        segment_ids=["seg00012", "seg00013"],
        segment_cn=[(3.0, 0.0), (2.0, None)],
    )
    e = _entries(_with(g))[0]
    assert e["evidence"] == [
        "One parental copy lost over part of the gene; 3 copies of the other remain; "
        "no counted mutation found."
    ]
    assert "seg00012 (total 3, minor 0), seg00013 (total 2, alleles not known)" in str(e["detail"])
    assert "Lowest copy number where a copy is lost: 3" in e["detail"]


@pytest.mark.parametrize(
    ("source_format", "status"),
    [
        ("ascat", "validated"),
        ("gdc_ascat", "validated"),
        ("facets", "not validated"),
        ("generic", "not validated"),
    ],
)
def test_likely_validated_only_for_array_input(
    monkeypatch: pytest.MonkeyPatch, source_format: str, status: str
) -> None:
    patch_validated(monkeypatch, "two_hit.likely")
    entry = _entries(_with(_gene(), source_format=source_format))[0]
    assert entry["is_supported"] is (status == "validated")


def test_failed_input_quality_stops_validated(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_validated(monkeypatch, "two_hit.likely")
    r = _with(_gene())
    assert r.qc is not None and _entries(r)[0]["is_supported"]
    r = r.model_copy(update={"qc": r.qc.model_copy(update={"verdict": "fails"})})
    assert not _entries(r)[0]["is_supported"]


def test_a_failed_check_is_not_said_once_validated(monkeypatch: pytest.MonkeyPatch) -> None:
    assert "'Two hits, likely' did not pass all of its checks" in _md(_gene())
    patch_validated(monkeypatch, "two_hit.likely")
    md = _md(_gene())
    assert "has not been tested yet" not in md and "did not pass all of its checks" not in md
    assert "check against GISTIC. The other answers carry no label;" in md


@pytest.mark.parametrize("text", ["Benign", "Conflicting_interpretations_of_pathogenicity"])
@pytest.mark.parametrize("answer", ["possible", "uncertain", "no_hit"])
def test_blocking_clinvar_label_is_named(text: str, answer: str) -> None:
    kw: dict[str, Any] = {"label": "uncertain", "classification": "Missense_Mutation"}
    blocked = _event(_row(clinvar=text, **kw), counted=False, in_loh=False)
    counted = [_event(in_loh=False)] if answer == "possible" else []
    r = _with(_gene(answer, events=[*counted, blocked]))
    assert "not counted, ClinVar's label is benign or conflicting" in " ".join(
        _entries(r)[0]["evidence"]
    )
    assert CLINVAR in td.two_hit_markdown(r)
    unclear = _event(_row(clinvar="Uncertain_significance", **kw), counted=False, in_loh=False)
    r = _with(_gene(answer, events=[*counted, unclear]))
    assert "not counted, no clear label as damaging" in str(_entries(r)[0])
    assert CLINVAR not in td.two_hit_markdown(r)


def test_prediction_scores_are_shown_only() -> None:
    text = str(_entries(_with(_gene(events=[_event(_row(sift="deleterious(0)"))])))[0])
    assert 'SIFT in the file: "deleterious(0)" (shown only; does not affect the answer)' in text


@pytest.mark.parametrize("n", [3, 30])
@pytest.mark.parametrize("answer", ["no_hit", "cant_tell"])
def test_folded_groups_name_their_genes(answer: str, n: int) -> None:
    reason = "vcf" if answer == "cant_tell" else None
    kw: dict[str, Any] = {"reason": reason, "copy_state": "no_copy_lost"}
    md = _md(*[_gene(answer, f"G{i}", **kw) for i in range(n)])
    assert f"- {', '.join(f'G{i}' for i in range(n))}\n" in md


def test_partly_loh_x_gene_gives_the_true_lowest_copy_number() -> None:
    g = _gene(
        "cant_tell",
        "KDM6A",
        reason="chromosome_x",
        loh_whole_gene=False,
        copies_left=3.0,  # over the LOH part only
        segment_ids=["seg00012", "seg00013"],
        segment_cn=[(3.0, 0.0), (2.0, 1.0)],
    )
    assert "Lowest copy number over the gene: 2" in _entries(_with(g))[0]["detail"]


def test_rounded_limit_never_contradicts_its_ending() -> None:
    assert _share_line(0.95, 0.88, 0.996).endswith("88% to just under 100%); some may be normal.")
    assert _share_line(0.6, 0.5, 0.748).endswith(
        "50% to just under 75%); some appear to be normal."
    )


def test_untested_likely_answers_say_so(monkeypatch: pytest.MonkeyPatch) -> None:
    status = dict(vs.load_validation_status())
    entry = status["two_hit.likely"].model_copy(update={"evidence": "checks H1-H5 not run"})
    for shown in (status | {"two_hit.likely": entry}, {}):
        monkeypatch.setattr(vs, "load_validation_status", lambda shown=shown: shown)
        assert "'Two hits, likely' has not been tested yet." in td._status_sentence()
