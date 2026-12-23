"""Chat re-runs with any analysis parameter, saved to a run folder (4b, single tumour)."""

import json
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pytest

from onca.agent import reruns as reruns_mod
from onca.agent.audit import AuditLog
from onca.agent.chat import ChatSession
from onca.agent.egress import EgressGate
from onca.agent.grounding import SLOT
from onca.agent.lookups import Lookups, ToolInputError
from onca.agent.model import (
    FakeModel,
    ModelError,
    ModelResponse,
    ToolCall,
    text_response,
    tool_response,
)
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.reruns import (
    DIFF_CAP,
    DiffScope,
    SettingItem,
    diff_findings,
    diff_out,
    settings_params,
)
from onca.agent.workspace import ChatWorkspace
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.evidence.model import Finding
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.models import TumourProfile
from onca.results import read_results, write_results
from onca.tools.registry import default_tools
from tests.agent.support import answer_json
from tests.compare.helpers import AMP, base_specs
from tests.helpers import make_profile
from tests.test_cin_signatures import FakeBackend


def amp6_session(
    tmp_path: Path,
    responses: list[ModelResponse],
    *,
    bundle: bool = True,
    opener: Callable[[Path], bool] = lambda p: True,
) -> tuple[ChatSession, FakeModel]:
    """A chat over a tumour whose chr11 amplification is total 6 (3x ploidy): amplified at the
    default factor 2, not at 3.5."""
    specs = [
        (c, s, e, 6.0, 4.0, 2.0) if (c, s, e) == (AMP[0], AMP[1], AMP[2]) else (c, s, e, t, ma, mi)
        for c, s, e, t, ma, mi in base_specs()
    ]
    profile = make_profile(specs, label="CANARY-RR-1")
    results, evidence = run_analysis_with_evidence(profile, default_tools(FakeBackend()))
    folder = tmp_path / "CANARY-RR-1"
    folder.mkdir()
    write_results(results, folder / "results.json")
    write_bundle(evidence, folder, folder / "results.json")
    fake = FakeModel(responses)
    gate = EgressGate(fake, AuditLog(tmp_path / "audit"))
    session = ChatSession(
        results,
        gate,
        profile=profile,
        tools_factory=lambda: default_tools(FakeBackend()),
        bundle=evidence if bundle else None,
        results_path=folder / "results.json",
        workspace=ChatWorkspace(tmp_path / "data", "sess"),
        opener=opener,
    )
    return session, fake


def rerun(**kw: Any) -> ToolCall:
    base: dict[str, Any] = {
        "chromosomes": None,
        "ploidy": None,
        "tools": None,
        "settings": None,
        "tumour": None,
    }
    return ToolCall(id="r", name="rerun_analysis", input={**base, **kw})


def setting(parameter: str, value: float) -> dict[str, Any]:
    return {"parameter": parameter, "value": value}


def error_of(fake: FakeModel) -> str:
    result = fake.requests[1].messages[-1]["content"][0]
    assert result["is_error"]
    return str(result["content"])


def test_setting_change_runs_and_saves_a_run_folder(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])]),
            text_response(answer_json()),
        ],
    )
    turn = s.ask("What if amplification needed 3.5 times ploidy?")
    run = s.runs["x1"]
    saved = read_results(run.tumours[None])
    assert saved.tool_results["gene_cn"].provenance.params == {"gene.amp_ploidy_factor": 3.5}
    assert (run.folder / "evidence" / "findings.json").exists()
    assert any(line.startswith("Re-run x1 saved in ") for line in turn.files)
    sent = json.loads(fake.requests[1].messages[-1]["content"][0]["content"])
    assert sent["run"] == "x1" and sent["exploratory"] is True
    assert sent["settings"] == {"gene.amp_ploidy_factor": "{x1:setting.gene.amp_ploidy_factor}"}
    assert s.values["x1:setting.gene.amp_ploidy_factor"].display == "3.5"
    assert s.ref_status[sent["ref"]].exploratory is True


def test_unknown_setting_is_refused_with_nearest_names(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response([rerun(settings=[setting("gene.amp_factor", 3)])]),
            text_response(answer_json()),
        ],
    )
    s.ask("go")
    assert "gene.amp_ploidy_factor" in error_of(fake)
    assert ".." not in error_of(fake) and error_of(fake).endswith(".")
    assert s.runs == {} and not (tmp_path / "data" / "chat").exists()


def test_out_of_range_setting_states_the_range(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 9)])]),
            text_response(answer_json()),
        ],
    )
    s.ask("go")
    assert "between 1.25 and 5" in error_of(fake)
    assert s.runs == {} and not (tmp_path / "data" / "chat").exists()


def test_conflicting_settings_are_refused(tmp_path: Path) -> None:
    both = [setting("arm.neutral_fraction", 0.5), setting("arm.altered_fraction", 0.5)]
    s, fake = amp6_session(
        tmp_path, [tool_response([rerun(settings=both)]), text_response(answer_json())]
    )
    s.ask("go")
    assert "must be below" in error_of(fake)
    assert s.runs == {} and not (tmp_path / "data" / "chat").exists()


def test_original_settings_are_checked_with_the_new_ones() -> None:
    base = {"aneuploidy": {"arm.altered_fraction": 0.5}}
    with pytest.raises(ToolInputError, match="must be below"):
        settings_params([SettingItem(parameter="arm.neutral_fraction", value=0.5)], base)
    merged = settings_params([SettingItem(parameter="gene.borderline", value=0.2)], base)
    assert merged["aneuploidy"] == {"arm.altered_fraction": 0.5}
    assert merged["gene_cn"] == {"gene.borderline": 0.2}


def test_unwritable_data_dir_reports_and_keeps_session(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def refuse(*args: object, **kwargs: object) -> None:
        raise PermissionError("a private path")

    monkeypatch.setattr(reruns_mod, "write_directory", refuse)
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])]),
            text_response(answer_json()),
            text_response(answer_json()),
        ],
    )
    s.ask("go")
    message = error_of(fake)
    assert "could not be saved (PermissionError)" in message and "private" not in message
    assert s.runs == {}
    s.ask("still there?")
    assert len(fake.requests) == 3


def test_run_folder_is_audited_locally(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])]),
            text_response(answer_json()),
        ],
    )
    s.ask("go")
    run = s.runs["x1"]
    local = [e for e in AuditLog(tmp_path / "audit").entries() if e.outcome == "local"]
    assert len(local) == 1 and str(run.folder) in (local[0].reason or "")
    for request in fake.requests:
        text = json.dumps(request.model_dump(mode="json"))
        assert str(run.folder) not in text and str(s.workspace.root) not in text


def test_tumour_must_be_empty_for_one_tumour(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path, [tool_response([rerun(tumour="A")]), text_response(answer_json())]
    )
    s.ask("go")
    assert "one tumour" in error_of(fake) and s.runs == {}


def test_second_rerun_is_x2(tmp_path: Path) -> None:
    s, _ = amp6_session(
        tmp_path,
        [
            tool_response([rerun(ploidy=2.0)]),
            tool_response([rerun(settings=[setting("wgd.fraction", 0.6)])]),
            text_response(answer_json()),
        ],
    )
    s.ask("go")
    assert list(s.runs) == ["x1", "x2"]


def finding(fid: str, **kw: Any) -> Finding:
    return Finding(id=fid, title=fid, tool="t", **kw)


def diff_of(fake: FakeModel) -> Any:
    return json.loads(fake.requests[1].messages[-1]["content"][0]["content"])["diff"]


def test_planted_amplification_changes_with_amp_factor(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])]),
            text_response(answer_json()),
        ],
    )
    s.ask("go")
    diff = diff_of(fake)
    assert {"finding": "gene:CCND1", "before": "amplification", "after": "gain"} in diff[
        "calls_changed"
    ]
    assert any(f.startswith("region:amplification-11-") for f in diff["only_in_original"])


def test_diff_values_are_slots_filled_locally(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path, [tool_response([rerun(ploidy=3.0)]), text_response(answer_json())]
    )
    s.ask("go")
    moved = [m for m in diff_of(fake)["values_moved"] if m["finding"] == "ploidy"]
    assert moved == [
        {
            "finding": "ploidy",
            "before": "{x1:diff.ploidy.before}",
            "after": "{x1:diff.ploidy.after}",
        }
    ]
    assert s.values["x1:diff.ploidy.after"].exploratory is True
    assert s.values["x1:diff.ploidy.before"].exploratory is False


def test_same_settings_say_nothing_changed(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 2.0)])]),
            text_response(answer_json()),
        ],
    )
    s.ask("go")
    diff = diff_of(fake)
    for key in ("calls_changed", "borderline_changed", "values_moved"):
        assert diff[key] == []
    assert diff["only_in_original"] == [] and diff["only_in_rerun"] == []
    assert diff["more"] == 0
    assert diff["note"] == "No call, borderline flag or value changed."


ALL_OF_T = DiffScope(tools=frozenset({"t"}), chromosomes=None)


def listed_ids(diff: dict[str, Any]) -> list[str]:
    ids = [c["finding"] for k in ("calls_changed", "borderline_changed") for c in diff[k]]
    ids += [m["finding"] for m in diff["values_moved"]]
    return ids + diff["only_in_original"] + diff["only_in_rerun"]


def test_subset_rerun_lists_only_rerun_chromosomes(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response(
                [rerun(chromosomes=["11"], settings=[setting("gene.amp_ploidy_factor", 3.5)])]
            ),
            text_response(answer_json()),
        ],
    )
    s.ask("go")
    diff = diff_of(fake)
    assert s.bundle is not None
    chr11 = {
        f"gene:{r['symbol']}" for r in s.bundle.tables["genes"] if str(r["chromosome"]) == "11"
    }
    for fid in listed_ids(diff):
        if fid.startswith("arm:"):
            assert fid in ("arm:11p", "arm:11q"), fid
        elif fid.startswith("gene:"):
            assert fid in chr11, fid
        elif fid.startswith("region:"):
            assert fid.split("-")[1] == "11", fid
        elif fid.startswith("genes_other:"):
            assert fid == "genes_other:11", fid
        else:  # a genome-wide value, computed on the subset
            assert fid in {
                "ploidy",
                "fga",
                "wgd",
                "wgii",
                "aneuploidy_score",
                "loh_fraction",
                "homdel_fraction",
                "purity",
                "genes_unchanged",  # panel-wide count, over the genes the subset covers
            }, fid
    assert "arm:1p" not in json.dumps(diff)
    assert {"finding": "gene:CCND1", "before": "amplification", "after": "gain"} in diff[
        "calls_changed"
    ]
    assert diff["more"] == 0 and diff["not_rerun"] > 0


def test_tools_subset_rerun_counts_tools_not_run(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path, [tool_response([rerun(tools=["gene_cn"])]), text_response(answer_json())]
    )
    s.ask("go")
    diff = diff_of(fake)
    assert diff["only_in_original"] == [] and diff["not_rerun"] > 0
    assert all(i.startswith(("gene:", "region:")) for i in listed_ids(diff))
    assert diff["note"] == (
        "No call, borderline flag or value changed among the re-run findings; "
        "findings outside the re-run were not compared."
    )


def test_diff_lists_borderline_changes_in_scope_only() -> None:
    scope = DiffScope(frozenset({"t"}), frozenset({"1"}), {"A": "1", "B": "2"})
    before = [finding("gene:A", borderline=False), finding("gene:B", borderline=False)]
    after = [finding("gene:A", borderline=True), finding("gene:B", borderline=True)]
    diff = diff_findings(before, after, scope=scope)
    assert [(c.finding, c.before, c.after) for c in diff.borderline] == [("gene:A", "no", "yes")]
    assert diff.not_rerun == 1


def test_diff_lists_findings_only_in_rerun_in_scope_only() -> None:
    scope = DiffScope(frozenset({"t"}), frozenset({"11"}))
    before = [finding("arm:11p", call="gain")]
    after = [
        finding("arm:11p", call="gain"),
        finding("region:amplification-11-100", call="amplification"),
        finding("region:amplification-3-100", call="amplification"),
        Finding(id="other", title="other", tool="u"),
    ]
    diff = diff_findings(before, after, scope=scope)
    assert diff.only_in_rerun == ["region:amplification-11-100"]
    assert diff.only_in_original == [] and diff.not_rerun == 2


def test_diff_is_capped() -> None:
    before = [finding(f"gene:G{i}", call="neutral") for i in range(50)]
    after = [finding(f"gene:G{i}", call="gain") for i in range(50)]
    out = diff_out(diff_findings(before, after, scope=ALL_OF_T), Lookups(Pseudonyms()), "x1:", "x1")
    assert len(out.calls_changed) == DIFF_CAP and out.more == 10


def test_diff_out_carries_borderline_changes_in_words() -> None:
    before = [finding("gene:A", call="gain", borderline=False)]
    after = [finding("gene:A", call="gain", borderline=True)]
    out = diff_out(diff_findings(before, after, scope=ALL_OF_T), Lookups(Pseudonyms()), "x1:", "x1")
    assert [(c.finding, c.before, c.after) for c in out.borderline_changed] == [
        ("gene:A", "no", "yes")
    ]
    assert out.calls_changed == [] and out.note is None


def test_diff_out_lists_findings_only_in_the_rerun_and_only_in_the_original() -> None:
    before = [finding("gene:A", call="gain"), finding("gene:OLD", call="gain")]
    after = [finding("gene:A", call="gain"), finding("gene:NEW", call="gain")]
    out = diff_out(diff_findings(before, after, scope=ALL_OF_T), Lookups(Pseudonyms()), "x1:", "x1")
    assert out.only_in_rerun == ["gene:NEW"]
    assert out.only_in_original == ["gene:OLD"]
    assert out.note is None and out.more == 0


def test_comparison_kind_without_a_tool_is_out_of_scope() -> None:
    from onca.compare.model import Comparison

    c = Comparison.model_construct(kind="future", key="k")
    assert DiffScope(frozenset({"t"}), None).covers_comparison(c) is False


def test_no_original_evidence_gives_null_diff(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [tool_response([rerun(ploidy=3.0)]), text_response(answer_json())],
        bundle=False,
    )
    s.ask("go")
    sent = json.loads(fake.requests[1].messages[-1]["content"][0]["content"])
    assert sent["diff"] is None
    assert "No diff: the original analysis has no evidence to compare with." in sent["note"]


def test_subset_with_no_changes_does_not_say_all_clear() -> None:
    before = [finding("gene:A", call="gain"), finding("gene:B", call="gain")]
    after = [finding("gene:A", call="gain")]
    scope = DiffScope(frozenset({"t"}), frozenset({"1"}), {"A": "1", "B": "2"})
    out = diff_out(diff_findings(before, after, scope=scope), Lookups(Pseudonyms()), "x1:", "x1")
    assert out.not_rerun == 1 and out.more == 0
    assert out.note == (
        "No call, borderline flag or value changed among the re-run findings; "
        "findings outside the re-run were not compared."
    )
    full = diff_out(
        diff_findings(before, before, scope=ALL_OF_T), Lookups(Pseudonyms()), "x1:", "x1"
    )
    assert full.note == "No call, borderline flag or value changed."


def lookup_call(name: str = "evidence", **kw: Any) -> ToolCall:
    base: dict[str, Any] = {"tumour": None, "run": None}
    if name == "evidence":
        base["finding"] = "gene:CCND1"
    else:
        base["chromosome"] = "11"
    return ToolCall(id="e", name=name, input={**base, **kw})


def last_result(fake: FakeModel, index: int) -> Any:
    return fake.requests[index].messages[-1]["content"][0]


AMP_RERUN = rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])


def test_evidence_on_a_run_explains_the_new_call(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response([AMP_RERUN]),
            tool_response([lookup_call(run="x1")]),
            text_response(answer_json()),
        ],
    )
    s.ask("go")
    out = json.loads(last_result(fake, 2)["content"])
    assert out["call"] == "gain"
    assert out["values"] and all(s.values[v].exploratory for v in out["values"])
    assert s.ref_status[out["ref"]].exploratory is True
    assert all(s.values[v].name.startswith("x1: ") for v in out["values"])


def test_chromosome_on_a_run_is_exploratory(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response([AMP_RERUN]),
            tool_response([lookup_call("chromosome", run="x1")]),
            text_response(answer_json()),
        ],
    )
    s.ask("go")
    out = json.loads(last_result(fake, 2)["content"])
    assert out["values"] and all(s.values[v].exploratory for v in out["values"])


def test_unknown_run_is_refused_with_valid_runs(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [tool_response([lookup_call(run="x9")]), text_response(answer_json())],
    )
    s.ask("go")
    assert last_result(fake, 1)["is_error"]
    assert "No such run 'x9'. Runs so far: none." in last_result(fake, 1)["content"]


def test_original_lookup_still_not_exploratory(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response([AMP_RERUN]),
            tool_response([lookup_call()]),
            text_response(answer_json()),
        ],
    )
    s.ask("go")
    out = json.loads(last_result(fake, 2)["content"])
    assert out["call"] == "amplification"
    assert out["values"] and not any(s.values[v].exploratory for v in out["values"])


@pytest.mark.parametrize("bundle", [True, False])
def test_tools_stay_the_same_after_a_rerun(tmp_path: Path, bundle: bool) -> None:
    # The API ties the model's thinking to `system` and `tools`: a later request that changes
    # them can be refused.
    s, fake = amp6_session(
        tmp_path,
        [tool_response([AMP_RERUN]), text_response(answer_json()), text_response(answer_json())],
        bundle=bundle,
    )
    s.ask("go")
    s.ask("again")
    assert list(s.runs) == ["x1"]
    first, *later = fake.requests
    assert [r.tools for r in later] == [first.tools] * 2
    assert [r.system for r in later] == [first.system] * 2
    tools = {t.name: t.input_schema for t in first.tools}
    for name in ("evidence", "chromosome", "draw"):
        assert tools[name]["properties"]["run"] == {"anyOf": [{"type": "string"}, {"type": "null"}]}
        assert "run" in tools[name]["required"]


def test_a_rerun_that_fails_is_shown_to_the_user(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def boom(*a: object, **k: object) -> None:
        raise RuntimeError("C:/secret/path")

    monkeypatch.setattr("onca.agent.chat.run_analysis_with_evidence", boom)
    s, fake = amp6_session(tmp_path, [tool_response([AMP_RERUN]), text_response(answer_json())])
    turn = s.ask("go")
    assert error_of(fake) == "The re-analysis failed (RuntimeError)."
    assert turn.notes == ["A re-run was not done: The re-analysis failed (RuntimeError)."]


def test_a_failed_turn_takes_its_rerun_out_of_the_chat_but_reports_it(tmp_path: Path) -> None:
    def fail(request: object) -> ModelResponse:
        raise ModelError("server", "down")

    s, _ = amp6_session(
        tmp_path,
        [
            tool_response([AMP_RERUN]),
            fail,
            tool_response([AMP_RERUN]),
            text_response(answer_json()),
        ],
    )
    with pytest.raises(ModelError):
        s.ask("go")
    assert s.runs == {} and s.messages == []
    [line] = s.last_local.files
    assert line.startswith("Re-run x1 saved in ")
    assert [r.name for r in s.ask("go").runs] == ["x2"]  # x1's folder is kept, so not reused
    assert list(s.runs) == ["x2"]


def test_a_run_that_was_not_made_is_refused(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response([lookup_call(run="x1")]),
            tool_response([lookup_call()]),
            text_response(answer_json()),
        ],
        bundle=False,
    )
    s.ask("go")
    assert last_result(fake, 1)["is_error"] is True
    assert last_result(fake, 1)["content"] == "No such run 'x1'. Runs so far: none."
    assert "has no evidence" in last_result(fake, 2)["content"]


def test_run_lookup_works_without_original_evidence(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response([AMP_RERUN]),
            tool_response([lookup_call(run="x1")]),
            tool_response([lookup_call()]),
            text_response(answer_json()),
        ],
        bundle=False,
    )
    s.ask("go")
    assert json.loads(last_result(fake, 2)["content"])["call"] == "gain"
    assert "has no evidence" in last_result(fake, 3)["content"]


# --- local run cards on TurnResult (browser-UI Task 6) -------------------------------------


def _strings(node: Any) -> list[str]:
    if isinstance(node, str):
        return [node]
    if isinstance(node, dict):
        return [s for k, v in node.items() for s in (*_strings(k), *_strings(v))]
    if isinstance(node, list):
        return [s for v in node for s in _strings(v)]
    return []


def test_rerun_turn_has_run_card_with_filled_diff(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])]),
            text_response(answer_json()),
            text_response(answer_json()),
        ],
    )
    turn = s.ask("What if amplification needed 3.5 times ploidy?")
    assert turn.drawings == []
    [card] = turn.runs
    assert card.name == "x1" and card.folder == s.runs["x1"].folder
    assert card.scope == "whole genome"
    assert card.settings == {"gene.amp_ploidy_factor": "3.5"}
    assert card.tumours == []
    assert card.diff is not None
    assert not any(SLOT.search(x) for x in _strings(card.diff))
    assert {"finding": "gene:CCND1", "before": "amplification", "after": "gain"} in card.diff[
        "calls_changed"
    ]
    # The model saw the same diff, with slots.
    assert diff_of(fake)["calls_changed"] == card.diff["calls_changed"]
    # Cards are per turn: the next turn made no run and carries none.
    assert s.ask("And now?").runs == []


def test_run_card_values_are_the_slot_display_text(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [tool_response([rerun(ploidy=3.0, chromosomes=["8", "11"])]), text_response(answer_json())],
    )
    [card] = s.ask("go").runs
    assert card.scope == "chromosomes 8, 11" and card.settings == {}
    assert card.diff is not None
    moved = [m for m in card.diff["values_moved"] if m["finding"] == "ploidy"]
    assert moved == [
        {
            "finding": "ploidy",
            "before": s.values["x1:diff.ploidy.before"].display,
            "after": s.values["x1:diff.ploidy.after"].display,
        }
    ]
    # The model's copy keeps the slots.
    sent = [m for m in diff_of(fake)["values_moved"] if m["finding"] == "ploidy"]
    assert sent[0]["after"] == "{x1:diff.ploidy.after}"


def test_run_card_without_original_evidence_has_no_diff(tmp_path: Path) -> None:
    s, _ = amp6_session(
        tmp_path, [tool_response([rerun()]), text_response(answer_json())], bundle=False
    )
    [card] = s.ask("go").runs
    assert card.diff is None


def test_rolled_back_turn_leaves_no_card(tmp_path: Path) -> None:
    def fail(_request: Any) -> ModelResponse:
        raise ModelError("network", "The model service could not be reached.")

    s, fake = amp6_session(
        tmp_path,
        [tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])]), fail],
    )
    with pytest.raises(ModelError):  # the turn fails after the re-run was made
        s.ask("go")
    fake._responses.append(text_response(answer_json()))
    again = s.ask("go on")
    assert again.runs == [] and again.drawings == []


@pytest.mark.parametrize(("given", "want"), [(True, "not_recomputed"), (False, "no_mutations")])
def test_rerun_says_subclonal_not_recomputed(tmp_path: Path, given: bool, want: str) -> None:
    from onca import subclonal_display as sd
    from tests.test_subclonal_display import _ev

    s, _ = amp6_session(
        tmp_path,
        [
            tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])]),
            text_response(answer_json()),
        ],
    )
    s.results = s.results.model_copy(
        update={"mutations_given": given, "subclonal": _ev("yes") if given else None}
    )
    s.ask("What if amplification needed 3.5 times ploidy?")
    saved = read_results(s.runs["x1"].tumours[None])
    assert saved.subclonal is None and sd.state(saved) == want
    if given:
        assert sd.subclonal_lines(saved) == [sd.NOT_RECOMPUTED]


# --- a chromosome subset keeps the original baseline (CHAT-01) ------------------------------


def one_altered(
    chromosome: str, total: float, major: float, minor: float, ploidy: float | None = None
) -> TumourProfile:
    """Every autosome at 1+1 but one, whole, at the given copy number."""
    specs = [
        (c, 1, chromosome_length(GenomeBuild.GRCH38, c))
        + ((total, major, minor) if c == chromosome else (2.0, 1.0, 1.0))
        for c in (*AUTOSOMES, "X")
    ]
    return make_profile(specs, ploidy=ploidy)


def profile_session(
    tmp_path: Path, profile: TumourProfile, responses: list[ModelResponse]
) -> tuple[ChatSession, FakeModel]:
    results, evidence = run_analysis_with_evidence(profile, default_tools(FakeBackend()))
    fake = FakeModel(responses)
    session = ChatSession(
        results,
        EgressGate(fake, AuditLog(tmp_path / "audit")),
        profile=profile,
        tools_factory=lambda: default_tools(FakeBackend()),
        bundle=evidence,
        workspace=ChatWorkspace(tmp_path / "data", "sess"),
    )
    return session, fake


@pytest.mark.parametrize(
    ("chromosome", "cn", "gene", "call"),
    [("8", (3.0, 2.0, 1.0), "gene:MYC", "gain"), ("17", (1.0, 1.0, 0.0), "gene:TP53", "loss")],
)
@pytest.mark.parametrize("supplied", [None, 2.0])
def test_subset_rerun_keeps_calls_of_a_wholly_altered_chromosome(
    tmp_path: Path,
    chromosome: str,
    cn: tuple[float, float, float],
    gene: str,
    call: str,
    supplied: float | None,
) -> None:
    s, fake = profile_session(
        tmp_path,
        one_altered(chromosome, *cn, ploidy=supplied),
        [
            tool_response([rerun(chromosomes=[chromosome])]),
            tool_response([lookup_call(finding=gene, run="x1")]),
            text_response(answer_json()),
        ],
    )
    turn = s.ask("go")
    sent = json.loads(last_result(fake, 1)["content"])
    # Nothing but the chromosomes changed, so no call may change.
    assert sent["diff"]["calls_changed"] == [] and sent["diff"]["borderline_changed"] == []
    assert "ploidy" not in [m["finding"] for m in sent["diff"]["values_moved"]]
    saved = read_results(s.runs["x1"].tumours[None])
    assert "wgd" not in saved.tool_results  # defined on the whole genome, as CIN is
    assert saved.qc == s.results.qc  # the input's quality, not that of a slice of it
    assert "Whole-genome doubling was not re-run" in sent["note"]
    assert "cannot be compared with the original's" in sent["note"]
    assert turn.runs[0].note == sent["note"]
    evidence = json.loads(last_result(fake, 2)["content"])
    assert evidence["call"] == call
    held = "against the original analysis's ploidy" in sent["note"]
    assert held is (supplied is None)
    assert any("ploidy held at the original" in n for n in turn.notes) is held


def test_subset_rerun_uses_a_ploidy_the_user_sets(tmp_path: Path) -> None:
    s, fake = profile_session(
        tmp_path,
        one_altered("8", 4.0, 3.0, 1.0),
        [tool_response([rerun(chromosomes=["8"], ploidy=4.0)]), text_response(answer_json())],
    )
    turn = s.ask("go")
    assert {"finding": "gene:MYC", "before": "gain", "after": "neutral"} in diff_of(fake)[
        "calls_changed"
    ]
    assert any("ploidy set to 4" in n for n in turn.notes)


def test_whole_genome_rerun_still_estimates_its_ploidy(tmp_path: Path) -> None:
    s, fake = profile_session(
        tmp_path,
        one_altered("8", 4.0, 3.0, 1.0),
        [tool_response([rerun()]), text_response(answer_json())],
    )
    s.ask("go")
    saved = read_results(s.runs["x1"].tumours[None])
    assert saved.tool_results["ploidy"].data["ploidy_source"] == "segments"
    assert saved.tool_results["wgd"].data == s.results.tool_results["wgd"].data
    assert diff_of(fake)["note"] == "No call, borderline flag or value changed."


def test_chromosome_x_alone_is_refused_with_the_reason(tmp_path: Path) -> None:
    s, fake = profile_session(
        tmp_path,
        one_altered("8", 4.0, 3.0, 1.0),
        [tool_response([rerun(chromosomes=["X"])]), text_response(answer_json())],
    )
    s.ask("go")
    assert "at least one autosome" in error_of(fake) and s.runs == {}
