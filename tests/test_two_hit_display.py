"""Two-hit wording on every surface (exact copy from design section 8)."""

from __future__ import annotations

from typing import Any, get_args

import pytest

from onca import two_hit_display as td
from onca.agent.grounding import POLICY
from onca.analysis import CUSTOM_PARAMS_FLAG
from onca.annotation import gene_panel
from onca.ingest.annotated import AnnotatedMutation
from onca.qc import QCCheck
from onca.results import AnalysisResults
from onca.subclonal_display import LOW_OVERLAP
from onca.tools.base import INPUT_OUTSIDE_VALIDATION
from onca.two_hit.model import CantTell, GeneTwoHit, MutationEvent, TwoHitBlock
from onca.validation_status import load_validation_status
from tests.helpers import patch_validated
from tests.test_subclonal_display import _ev, _results

FIXED = [
    "Inherited mutations are usually not in a tumour mutation file, and gene silencing is not "
    "checked, so 'one hit' does not mean the other copy works.",
    "Small deletions, rearrangements and poorly covered regions can be missed.",
    "Onca checks 1 tumour suppressors in its panel, not every known one.",
    "'Likely' means a copy is lost and a mutation expected or labelled as damaging was found. "
    "It does not prove that no working copy remains.",
    "For some tumour suppressors one altered copy can matter; Onca does not judge this.",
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
    }
    return MutationEvent(**(base | kw))


def _gene(answer: str = "likely", gene: str = "TP53", **kw: Any) -> GeneTwoHit:
    base: dict[str, Any] = {
        "gene": gene,
        "answer": answer,
        "reason": None,
        "copy_state": "copy_lost",
        "copies_left": 2.0,
        "segment_ids": ["seg00012"],
        "events": [_event()] if answer == "likely" else [],
        "filtered_hit": False,
        "unreadable_mutation": False,
    }
    return GeneTwoHit(**(base | kw))


def _with(*genes: GeneTwoHit, assay: str = "exome", state: str = "with_mutations") -> Any:
    block = TwoHitBlock(state=state, assay=assay, genes=list(genes))  # type: ignore[arg-type]
    return _results(None, True).model_copy(update={"two_hit": block})


def _md(*genes: GeneTwoHit, **kw: Any) -> str:
    return td.two_hit_markdown(_with(*genes, **kw))


def _entries(results: AnalysisResults) -> list[Any]:
    view: Any = td.block_view(results)
    return [g for group in [*view["groups"], *view["folded"]] for g in group["genes"]]


def _one_of_each() -> list[GeneTwoHit]:
    lone = _event(in_loh=False, mutated_share=None, mutated_share_high=None)
    unsure = _event(_row(label="uncertain", classification="Missense_Mutation"), counted=False)
    return [
        _gene("two_hits", "CDKN2A", copy_state="deleted", copies_left=0.1),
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
    entry = load_validation_status()["two_hit.likely"]
    assert entry.validated is False and entry.evidence == "checks H1-H5 not run"
    assert td.answer_status(_gene(), "exome") == "not validated"


def test_two_hits_is_never_validated(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_validated(monkeypatch, "two_hit.likely", "gene_cn.deep_deletion")
    g = _gene("two_hits", copy_state="deleted", copies_left=0.0, events=[_event()])
    assert td.answer_status(g, "exome") == "not validated"


def test_likely_validated_only_for_exome(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_validated(monkeypatch, "two_hit.likely")
    assert td.answer_status(_gene(), "exome") == "validated"
    for assay in ("wgs", "panel", "not_stated"):
        assert td.answer_status(_gene(), assay) == "not validated"
    for label in ("hotspot", "clinvar"):
        g = _gene(events=[_event(_row(label=label))])
        assert td.answer_status(g, "exome") == "not validated"
    both = _gene(events=[_event(_row(label="clinvar_and_hotspot"))])
    assert td.answer_status(both, "exome") == "validated"
    assert td.answer_status(_gene(copy_state="partly_deleted"), "exome") == "not validated"
    untested = _event(mutated_share=None, mutated_share_high=None)
    assert td.answer_status(_gene(events=[untested]), "exome") == "not validated"
    # A breaking change that decided nothing does not lend its status to a hotspot.
    for idle in (_event(in_loh=False), _event(mutated_share=0.4, mutated_share_high=0.5)):
        g = _gene(events=[_event(_row(label="hotspot")), idle])
        assert td.answer_status(g, "exome") == "not validated"


@pytest.mark.parametrize("flag", [CUSTOM_PARAMS_FLAG, INPUT_OUTSIDE_VALIDATION])
def test_usual_limits_stop_validated(monkeypatch: pytest.MonkeyPatch, flag: str) -> None:
    patch_validated(monkeypatch, "two_hit.likely")
    r = _with(_gene())
    assert _entries(r)[0]["status"] == "validated"
    tool = r.tool_results["gene_cn"]
    flagged = tool.model_copy(update={"qc_flags": [*tool.qc_flags, flag]})
    r = r.model_copy(update={"tool_results": {**r.tool_results, "gene_cn": flagged}})
    assert _entries(r)[0]["status"] == "not validated"
    assert td.cli_line(r).count("likely 1 (not validated)") == 1


def test_other_answers_have_no_badge() -> None:
    for g in _one_of_each()[2:]:
        assert td.answer_status(g, "exome") == ""


def test_loh_line_gives_copies_left() -> None:
    line = "One parental copy lost; 2 copies of the other remain; no counted mutation found."
    assert line in _entries(_with(_gene("one_hit")))[0]["evidence"]
    assert line in _md(_gene("one_hit"))
    part = _entries(_with(_gene("one_hit", copies_left=2.4567)))[0]["evidence"][0]
    assert "; 2.46 copies of the other remain;" in part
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


def test_share_above_one_is_never_printed() -> None:
    md = _md(_gene(events=[_event(mutated_share=1.3, mutated_share_high=1.5)]))
    assert "The reads fit a mutation on every remaining copy." in md
    assert "130%" not in md and "1.3" not in md
    low = _event(mutated_share=0.4, mutated_share_high=0.5)
    md = _md(_gene("possible", events=[low]))
    assert "about 40% of the remaining copies; some appear to be normal" in md


@pytest.mark.parametrize("answer", ["two_hits", "likely", "possible", "one_hit", "no_hit"])
def test_filtered_hit_is_said(answer: str) -> None:
    r = _with(_gene(answer, filtered_hit=True, unreadable_mutation=True))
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
    assert "No copy of the gene detected" in " ".join(_entries(_with(gone))[0]["evidence"])


def test_not_stated_assay_caution() -> None:
    assert td.NOT_STATED in _md(_gene(), assay="not_stated")
    assert td.NOT_STATED not in _md(_gene(), assay="exome")


def test_low_overlap_caution_shown(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_validated(monkeypatch, "two_hit.likely")
    r = _with(_gene()).model_copy(update={"subclonal": _ev("yes", qc_flags=["low_snv_overlap"])})
    assert LOW_OVERLAP in td.two_hit_markdown(r)
    assert _entries(r)[0]["status"] == "not validated"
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
        md = td.two_hit_markdown(r)
        assert line in md and "no hit" not in (md + td.cli_line(r)).lower()


def test_without_file_asks_for_a_maf() -> None:
    g = _gene("two_hits", "CDKN2A", copy_state="deleted", copies_left=0.0)
    r = _with(g, state="without_mutations")
    assert "add an annotated MAF to check the other genes" in td.two_hit_markdown(r)
    assert "CDKN2A" in td.two_hit_markdown(r)
    assert "add an annotated MAF" in td.cli_line(r)
    assert "annotated MAF" not in _md(g)


def test_detail_holds_segments_and_positions_apart_from_evidence() -> None:
    e = _entries(_with(_gene()))[0]
    span = next(g for g in gene_panel(_results(None, True).build) if g.gene == "TP53")
    detail, evidence = " ".join(e["detail"]), " ".join(e["evidence"])
    assert "seg00012" in detail and "7,670,000" in detail and f"{span.start:,}" in detail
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
                assert POLICY.search(line) is None, line
    assert POLICY.search(td.NOT_AVAILABLE_OLD) is None


def test_cli_line_counts_every_answer() -> None:
    assert td.cli_line(_with(*_one_of_each())) == (
        "Tumour suppressor check: two hits 1 (not validated); "
        "two hits, likely 1 (not validated); possible 1; uncertain 1; can't tell 1; one hit 1; "
        "no hit found 1"
    )
