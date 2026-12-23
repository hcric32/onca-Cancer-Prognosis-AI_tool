"""Re-runs in a comparison chat: per-tumour inputs, the comparison recomputed (4b Task 6).
Synthetic tumours, scripted model."""

import hashlib
import json
from pathlib import Path
from typing import Any

import pytest
from typer.testing import CliRunner

from onca.agent import commands
from onca.agent.audit import AuditLog
from onca.agent.compare_chat import ComparisonSession, key_line, load_chat_comparison
from onca.agent.egress import EgressGate
from onca.agent.model import FakeModel, ModelResponse, ToolCall, text_response, tool_response
from onca.agent.reruns import DiffScope, verdict_changes
from onca.agent.workspace import ChatWorkspace
from onca.cli import app
from onca.compare.output import read_comparison
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from onca.models import TumourProfile
from onca.results import write_results
from onca.tools.registry import default_tools
from tests.agent.support import answer_json
from tests.compare.helpers import base_specs
from tests.helpers import SegmentSpec, make_profile
from tests.test_cin_signatures import FakeBackend

runner = CliRunner()


def _analysed(tmp_path: Path, name: str, specs: list[SegmentSpec]) -> tuple[Path, TumourProfile]:
    profile = make_profile(specs, label=name)
    results, bundle = run_analysis_with_evidence(profile, default_tools(FakeBackend()))
    out = tmp_path / name
    out.mkdir(parents=True, exist_ok=True)
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    return out / "results.json", profile


def compare_session_with_profiles(
    tmp_path: Path,
    responses: list[ModelResponse],
    *,
    a: str = "primary",
    b: str = "met",
    with_profiles: tuple[str, ...] | None = None,
) -> tuple[ComparisonSession, FakeModel]:
    """A comparison of two synthetic tumours; B has the 8q gain (chr8 total 3, 2+1). Both
    tumours' profiles are given (or only those named in `with_profiles`)."""
    specs = base_specs()
    pa, prof_a = _analysed(tmp_path, "CANARY-CMP-A", specs)
    gained = [s for s in specs if s[0] != "8"] + [("8", 1, 145_138_636, 3.0, 2.0, 1.0)]
    pb, prof_b = _analysed(tmp_path, "CANARY-CMP-B", gained)
    out = tmp_path / "cmp"
    r = runner.invoke(
        app, ["compare", f"{a}={pa}", f"{b}={pb}", "--baseline", a, "--out", str(out)]
    )
    assert r.exit_code == 0, r.output
    path = out / "comparison.json"
    cf, tumours = load_chat_comparison(path)
    profiles = {a: prof_a, b: prof_b}
    if with_profiles is not None:
        profiles = {k: v for k, v in profiles.items() if k in with_profiles}
    fake = FakeModel(responses)
    session = ComparisonSession(
        cf,
        tumours,
        EgressGate(fake, AuditLog(tmp_path / "audit")),
        comparison_path=path,
        profiles=profiles,
        tools_factory=lambda: default_tools(FakeBackend()),
        workspace=ChatWorkspace(tmp_path / "data", "sess"),
        opener=lambda p: True,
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


GAIN_15 = [{"parameter": "arm.gain_offset", "value": 1.5}]


def _sent(fake: FakeModel, i: int = 1) -> Any:
    return fake.requests[i].messages[-1]["content"][0]


def _out(fake: FakeModel, i: int = 1) -> dict[str, Any]:
    return json.loads(_sent(fake, i)["content"])


def _change(out: dict[str, Any], finding: str) -> dict[str, Any]:
    return next(c for c in out["verdict_changes"] if c["pair"] == "A-B" and c["finding"] == finding)


def test_rerun_all_lists_verdict_changes(tmp_path: Path) -> None:
    # B has the 8q gain (3 copies, baseline 2); arm.gain_offset 1.5 needs 3.5, so 8q is neutral
    # in both and "only in" becomes "shared"
    s, fake = compare_session_with_profiles(
        tmp_path,
        [tool_response([rerun(tumour="all", settings=GAIN_15)]), text_response(answer_json())],
    )
    turn = s.ask("What if a gain needed one and a half extra copies?")
    out = _out(fake)
    assert set(out["tumours"]) == {"A", "B"}
    assert out["run"] == "x1" and out["exploratory"] is True
    assert out["settings"] == {"arm.gain_offset": "{x1:setting.arm.gain_offset}"}
    c = _change(out, "arm:8q")
    assert (c["before"], c["after"]) == ("only_in", "shared")
    run = s.runs["x1"]
    assert run.comparison == run.folder / "cmp" / "comparison.json"
    assert set(run.tumours) == {"A", "B"}
    refs = read_comparison(run.comparison).tumours
    assert [r.results for r in refs] == [str(run.tumours["A"]), str(run.tumours["B"])]
    assert (run.folder / "A" / "evidence" / "findings.json").exists()
    assert (run.folder / "cmp" / "tables" / "arms.tsv").exists()
    assert any(line.startswith("Re-run x1 saved in ") for line in turn.files)
    # The diff's value slots carry the run and tumour key, and belong to that tumour.
    for key, diff in out["tumours"].items():
        for moved in diff["values_moved"]:
            slot = moved["after"].strip("{}")
            assert slot.startswith(f"x1:{key}:") and s._tumour_of[slot] == key


def test_rerun_comparison_records_each_tumours_results_sha256(tmp_path: Path) -> None:
    # The draw of a run reads these digests (load_comparison_input checks them).
    s, _ = compare_session_with_profiles(
        tmp_path,
        [tool_response([rerun(tumour="B", settings=GAIN_15)]), text_response(answer_json())],
    )
    s.ask("Re-run B")
    run = s.runs["x1"]
    assert run.comparison is not None
    refs = {r.label: r for r in read_comparison(run.comparison).tumours}
    assert len(refs) == 2
    by_key = {t.key: t for t in s.tumours}
    rerun_b = run.tumours["B"]
    b_ref = refs[by_key["B"].label]
    assert b_ref.results == str(rerun_b)
    assert b_ref.results_sha256 == hashlib.sha256(rerun_b.read_bytes()).hexdigest()
    assert b_ref.results_sha256 != by_key["B"].sha256
    # A was not re-run: it keeps its saved file and digest.
    a_ref = refs[by_key["A"].label]
    assert a_ref.results == str(by_key["A"].results_path)
    assert a_ref.results_sha256 == by_key["A"].sha256


def test_rerun_one_tumour_with_new_settings_is_not_comparable(tmp_path: Path) -> None:
    # The comparison's own rule: findings made with different parameters are not comparable.
    s, fake = compare_session_with_profiles(
        tmp_path,
        [tool_response([rerun(tumour="B", settings=GAIN_15)]), text_response(answer_json())],
    )
    s.ask("What if the met's gains needed one and a half extra copies?")
    out = _out(fake)
    assert set(out["tumours"]) == {"B"}
    assert _change(out, "arm:8q")["after"] == "not_comparable"
    run = s.runs["x1"]
    assert set(run.tumours) == {"B"}
    refs = read_comparison(run.comparison).tumours
    assert refs[0].results == s.cf.tumours[0].results  # A's original results, unchanged
    assert refs[1].results == str(run.tumours["B"])
    assert "not comparable" in out["note"]


def test_rerun_one_tumour_without_settings_keeps_verdicts_comparable(tmp_path: Path) -> None:
    s, fake = compare_session_with_profiles(
        tmp_path,
        [tool_response([rerun(tumour="B")]), text_response(answer_json())],
    )
    s.ask("Re-run the met as it was.")
    out = _out(fake)
    assert out["verdict_changes"] == [] and out["more_verdict_changes"] == 0


def test_tumour_without_input_is_refused(tmp_path: Path) -> None:
    s, fake = compare_session_with_profiles(
        tmp_path,
        [
            tool_response([rerun(tumour="A")]),
            text_response(answer_json()),
            tool_response([rerun(tumour=None)]),
            text_response(answer_json()),
        ],
        with_profiles=("met",),
    )
    assert s.can_rerun
    s.ask("Re-run the primary.")
    sent = _sent(fake)
    assert sent["is_error"]
    assert sent["content"] == "Tumour A cannot be re-run: no matching input file was given for it."
    s.ask("Re-run it.")
    assert _sent(fake, 3)["content"] == "Name the tumour to re-run: one of A, B, or all."
    assert s.runs == {} and not (tmp_path / "data" / "chat").exists()


def test_no_profiles_offers_no_rerun(tmp_path: Path) -> None:
    s, _ = compare_session_with_profiles(tmp_path, [], with_profiles=())
    assert not s.can_rerun
    assert "rerun_analysis" not in {spec.name for spec in s._tool_specs()}


def test_rerun_tool_spec_names_keys_and_all(tmp_path: Path) -> None:
    s, _ = compare_session_with_profiles(tmp_path, [])
    spec = next(x for x in s._tool_specs() if x.name == "rerun_analysis")
    tumour = spec.input_schema["properties"]["tumour"]
    assert {"type": "string", "enum": ["A", "B", "all"]} in tumour["anyOf"]
    assert "not comparable" in spec.description and "all" in spec.description


def test_labels_never_leave_in_rerun_results(tmp_path: Path) -> None:
    look = ToolCall(
        id="e", name="evidence", input={"finding": "arm:8q", "tumour": "B", "run": "x1"}
    )
    s, fake = compare_session_with_profiles(
        tmp_path,
        [
            tool_response([rerun(tumour="B", settings=GAIN_15)]),
            text_response(answer_json()),
            tool_response([look]),
            text_response(answer_json()),
        ],
        a="CANARY-LBL-P",
        b="CANARY-LBL-M",
    )
    s.ask("What if tumour B's gains needed one and a half extra copies?")
    s.ask("Why is 8q called that way in tumour B after the re-run?")
    for request in fake.requests:
        text = json.dumps(request.model_dump(mode="json"))
        assert "CANARY-LBL-P" not in text and "CANARY-LBL-M" not in text
    # The key line and closing-line names are local and carry the labels.
    assert "B = CANARY-LBL-M" in key_line(s.tumours)
    diff_ids = [i for i in s.values if i.startswith("x1:B:diff.")]
    assert diff_ids and all(s.values[i].name.startswith("CANARY-LBL-M: ") for i in diff_ids)
    # The run lookup succeeds: exploratory values, local names "x1: <label>: ...".
    ev = _out(fake, 3)
    assert ev["tumour"] == "B" and ev["values"]
    for vid in ev["values"]:
        assert s.values[vid].exploratory
        assert s.values[vid].name.startswith("x1: CANARY-LBL-M:")


def test_verdict_changes_lists_one_sided_findings(tmp_path: Path) -> None:
    s, _ = compare_session_with_profiles(tmp_path, [])
    before = s.cf.pairs
    first = before[0]
    dropped = first.model_copy(update={"comparisons": first.comparisons[1:]})
    gone = first.comparisons[0]
    scope = DiffScope(frozenset({"wgd", "aneuploidy", "gene_cn"}), None)
    changes, outside = verdict_changes(before, [dropped], s._pair_key, scope=scope)
    assert len(changes) == 1 and outside == 0
    ch = changes[0]
    assert ch.finding == f"{gone.kind}:{gone.key}" and ch.pair == "A-B"
    assert (ch.before, ch.after) == (gone.verdict, None)
    assert verdict_changes([dropped], before, s._pair_key, scope=scope)[0][0].before is None
    # Out of scope (its tool was not re-run): counted, never listed.
    other = DiffScope(frozenset({"gene_cn"}), None)
    assert verdict_changes(before, [dropped], s._pair_key, scope=other) == ([], 1)


def test_chromosome_subset_rerun_lists_only_its_verdicts(tmp_path: Path) -> None:
    s, fake = compare_session_with_profiles(
        tmp_path,
        [
            tool_response([rerun(tumour="all", chromosomes=["8"], settings=GAIN_15)]),
            text_response(answer_json()),
        ],
    )
    s.ask("What if gains on chromosome 8 needed one and a half extra copies?")
    out = _out(fake)
    genes = {
        str(r["symbol"]): str(r["chromosome"]) for t in s.tumours for r in t.bundle.tables["genes"]
    }
    assert out["verdict_changes"]
    for c in out["verdict_changes"]:
        kind, key = c["finding"].split(":", 1)
        if kind == "arm":
            assert key in ("8p", "8q"), c
        elif kind == "gene":
            assert genes[key] == "8", c
        elif kind == "region":
            assert "-chr8:" in key, c
        else:
            assert c["finding"] == "wgd:wgd", c
    assert _change(out, "arm:8q")["after"] == "shared"
    assert out["verdicts_not_rerun"] > 0 and out["more_verdict_changes"] == 0
    for diff in out["tumours"].values():
        assert "arm:1p" not in json.dumps(diff)


def test_subset_rerun_without_settings_changes_no_verdict(tmp_path: Path) -> None:
    # B has three copies of all of chr8. Re-run on chr8 alone, its baseline must stay two, or
    # 8q would read as neutral in both tumours ("shared") and B as doubled.
    s, fake = compare_session_with_profiles(
        tmp_path,
        [
            tool_response([rerun(tumour="all", chromosomes=["8"])]),
            text_response(answer_json()),
        ],
    )
    turn = s.ask("Re-run on chromosome 8.")
    out = _out(fake)
    assert out["verdict_changes"] == [] and out["tumours"]["B"]["calls_changed"] == []
    assert "against the original analysis's ploidy" in out["note"]
    assert "Whole-genome doubling was not re-run" in out["note"]
    assert turn.runs[0].note == out["note"]
    assert any("ploidy held at the original (A 2." in n for n in turn.notes)


def test_rerun_all_names_tumours_without_input(tmp_path: Path) -> None:
    s, fake = compare_session_with_profiles(
        tmp_path,
        [tool_response([rerun(tumour="all", settings=GAIN_15)]), text_response(answer_json())],
        with_profiles=("met",),
    )
    s.ask("Re-run all with gains needing one and a half extra copies.")
    out = _out(fake)
    assert set(out["tumours"]) == {"B"}
    assert "Tumour A could not be re-run" in out["note"]
    assert "not comparable" in out["note"] and "re-run all" not in out["note"]
    assert "primary" not in out["note"] and "met" not in out["note"]


# --- CLI ------------------------------------------------------------------------------------


@pytest.fixture
def env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    return tmp_path


def _segments(env: Path, name: str, cn: int) -> tuple[Path, Path]:
    """A segments file and the results.json (with evidence) made from it."""
    seg = env / f"{name}.tsv"
    rows = ["chromosome\tstart\tend\tlog2\tcn"]
    rows += [f"{c}\t1\t1000000\t0.5\t{cn if c == 8 else 3}" for c in range(1, 9)]
    seg.write_text("\n".join(rows) + "\n", encoding="utf-8")
    profile = load_profile(seg, GenomeBuild.GRCH38)
    results, bundle = run_analysis_with_evidence(profile, default_tools(FakeBackend()))
    folder = env / name
    folder.mkdir()
    write_results(results, folder / "results.json")
    write_bundle(bundle, folder, folder / "results.json")
    return seg, folder / "results.json"


def _cli_comparison(env: Path) -> tuple[Path, Path, Path]:
    seg_a, ra = _segments(env, "CANARY-SEG-A", 3)
    seg_b, rb = _segments(env, "CANARY-SEG-B", 5)
    out = env / "cmp"
    r = runner.invoke(app, ["compare", f"primary={ra}", f"met={rb}", "--out", str(out)])
    assert r.exit_code == 0, r.output
    return out / "comparison.json", seg_a, seg_b


def test_cli_input_label_path_enables_reruns(env: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    path, seg_a, _ = _cli_comparison(env)
    fake = FakeModel(
        [tool_response([rerun(tumour="A", chromosomes=["8"])]), text_response(answer_json())]
    )
    monkeypatch.setattr(commands, "AnthropicAdapter", lambda: fake)
    out = runner.invoke(
        app,
        ["chat", str(path), "--input", f"primary={seg_a}"],
        input="Re-run tumour A on chromosome 8\nexit\n",
    )
    assert out.exit_code == 0, out.output
    assert "Re-run x1 saved in " in out.output
    assert (
        "Re-runs are off for met" in out.output and "Re-runs are off for primary" not in out.output
    )
    for request in fake.requests:
        assert str(seg_a) not in json.dumps(request.model_dump(mode="json"))


def test_cli_input_unknown_label_exits_2(env: Path) -> None:
    path, seg_a, _ = _cli_comparison(env)
    out = runner.invoke(app, ["chat", str(path), "--input", f"nobody={seg_a}"])
    assert out.exit_code == 2
    assert "primary" in out.output and "met" in out.output
    out = runner.invoke(app, ["chat", str(path), "--input", str(seg_a)])
    assert out.exit_code == 2
    out = runner.invoke(app, ["chat", str(path), "--input", f"primary={env / 'nope.tsv'}"])
    assert out.exit_code == 2


def test_cli_input_mismatch_turns_reruns_off_for_that_tumour(
    env: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    path, _, seg_b = _cli_comparison(env)
    monkeypatch.setattr(commands, "AnthropicAdapter", lambda: FakeModel([]))
    out = runner.invoke(
        app,
        ["chat", str(path), "--input", f"primary={seg_b}", "--input", f"met={seg_b}"],
        input="exit\n",
    )
    assert out.exit_code == 0, out.output
    assert "Re-runs are off for primary: " in out.output and "checksum" in out.output
    assert "Re-runs are off for met" not in out.output


def test_cli_single_tumour_input_takes_one_path(env: Path) -> None:
    seg, results = _segments(env, "CANARY-ONE", 3)
    out = runner.invoke(app, ["chat", str(results), "--input", str(seg), "--input", str(seg)])
    assert out.exit_code == 2


# --- local run cards on TurnResult (browser-UI Task 6) -------------------------------------


def test_comparison_rerun_card_lists_tumours(tmp_path: Path) -> None:
    from onca.agent.grounding import SLOT
    from tests.agent.test_reruns import _strings

    s, fake = compare_session_with_profiles(
        tmp_path,
        [
            tool_response([rerun(tumour="all", settings=GAIN_15)]),
            text_response(answer_json()),
            tool_response([rerun(tumour="B", chromosomes=["8"])]),
            text_response(answer_json()),
        ],
    )
    [card] = s.ask("What if a gain needed one and a half extra copies?").runs
    assert card.name == "x1" and card.folder == s.runs["x1"].folder
    assert card.tumours == ["A", "B"]
    assert card.scope == "whole genome"
    assert card.settings == {"arm.gain_offset": "1.5"}
    assert card.diff is not None
    assert set(card.diff["tumours"]) == {"A", "B"}
    assert not any(SLOT.search(x) for x in _strings(card.diff))
    assert card.diff["verdict_changes"] == _out(fake)["verdict_changes"]
    for key, diff in _out(fake)["tumours"].items():
        for i, moved in enumerate(diff["values_moved"]):
            shown = card.diff["tumours"][key]["values_moved"][i]["after"]
            assert shown == s.values[moved["after"].strip("{}")].display
    [second] = s.ask("Only B on chromosome 8").runs
    assert second.name == "x2" and second.tumours == ["B"] and second.scope == "chromosomes 8"


def test_tools_stay_the_same_after_a_comparison_rerun(tmp_path: Path) -> None:
    s, fake = compare_session_with_profiles(
        tmp_path,
        [tool_response([rerun(tumour="B", settings=GAIN_15)]), text_response(answer_json())],
    )
    s.ask("go")
    assert list(s.runs) == ["x1"]
    assert fake.requests[1].tools == fake.requests[0].tools
    assert fake.requests[1].system == fake.requests[0].system
