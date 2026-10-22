"""Chat never writes saved files (wider-chat spec §1, §12)."""

import hashlib
import json
from pathlib import Path

from onca.agent.audit import AuditLog
from onca.agent.chat import ChatSession
from onca.agent.compare_chat import ComparisonSession, load_chat_comparison
from onca.agent.egress import EgressGate
from onca.agent.model import FakeModel, ToolCall, text_response, tool_response
from onca.evidence.bundle import read_bundle
from onca.results import read_results
from tests.agent.support import answer_json, claim
from tests.agent.test_compare_chat import _comparison
from tests.compare.helpers import analysed


def _digest(folder: Path) -> dict[str, str]:
    return {
        str(p.relative_to(folder)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(folder.rglob("*"))
        if p.is_file()
    }


def test_comparison_chat_with_lookups_writes_nothing(tmp_path: Path) -> None:
    path = _comparison(tmp_path)
    watched = [tmp_path / "CANARY-CMP-A", tmp_path / "CANARY-CMP-B", path.parent]
    before = [_digest(f) for f in watched]
    assert all(before)  # each folder really holds files, so equality means something
    calls = [
        ToolCall(id="1", name="evidence", input={"finding": "wgd", "tumour": "A"}),
        ToolCall(id="2", name="chromosome", input={"chromosome": "8", "tumour": "B"}),
        ToolCall(id="3", name="compare_finding", input={"finding": "arm:8q", "pair": None}),
    ]
    cf, tumours = load_chat_comparison(path)
    fake = FakeModel([tool_response(calls), text_response(answer_json(claim("Done.", ["r1"])))])
    ComparisonSession(cf, tumours, EgressGate(fake, AuditLog(tmp_path / "audit"))).ask("Go")
    assert [_digest(f) for f in watched] == before


def test_single_tumour_chat_with_lookups_writes_nothing(tmp_path: Path) -> None:
    results_path = analysed(tmp_path, "CANARY-NT-1")
    folder = results_path.parent
    before = _digest(folder)
    assert any(Path(k).parts[0] == "evidence" for k in before)
    results = read_results(results_path)
    bundle = read_bundle(folder / "evidence", results_path)
    calls = [
        ToolCall(id="1", name="evidence", input={"finding": "wgd", "tumour": None}),
        ToolCall(id="2", name="chromosome", input={"chromosome": "11", "tumour": None}),
    ]
    fake = FakeModel([tool_response(calls), text_response(answer_json(claim("Done.", ["r1"])))])
    ChatSession(results, EgressGate(fake, AuditLog(tmp_path / "audit")), bundle=bundle).ask("Go")
    assert _digest(folder) == before


def _ev(run: str) -> ToolCall:
    return ToolCall(id="e", name="evidence", input={"finding": "wgd", "run": run})


def _all_accepted(fake: FakeModel, n: int) -> bool:
    """n tool results came back (each call's answer is the last message of its next request),
    none an error, and the first (the re-run) is run x1 with x1: value slots."""
    results = [
        b
        for r in fake.requests
        if isinstance(r.messages[-1]["content"], list)
        for b in r.messages[-1]["content"]
        if b.get("type") == "tool_result"
    ]
    if len(results) != n or any(b.get("is_error") is True for b in results):
        return False
    out = json.loads(results[0]["content"])  # the first call is the re-run
    return bool(
        out["run"] == "x1"
        and out["settings"]
        and all(v.startswith("{x1:") for v in out["settings"].values())
    )


def test_rerun_and_draw_session_writes_no_saved_file(tmp_path: Path) -> None:
    from tests.agent.test_compare_reruns import GAIN_15, compare_session_with_profiles
    from tests.agent.test_compare_reruns import rerun as cmp_rerun
    from tests.agent.test_draw import draw
    from tests.agent.test_reruns import amp6_session, rerun, setting

    done = text_response(answer_json())
    single_dir = tmp_path / "single"
    single_dir.mkdir()
    s, fake_s = amp6_session(
        single_dir,
        [
            tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])]),
            done,
            tool_response([_ev("x1")]),
            done,
            tool_response(
                [
                    draw(
                        run="x1",
                        figure="fig1",
                        style=[{"option": "fig.colours.deep_deletion", "value": "#FF0000"}],
                    )
                ]
            ),
            done,
            tool_response([draw()]),
            done,
        ],
    )
    folder = single_dir / "CANARY-RR-1"
    before = _digest(folder)
    assert any(Path(k).parts[0] == "evidence" for k in before)
    for q in ("Re-run", "Why?", "Draw the re-run", "Draw it"):
        s.ask(q)
    assert (single_dir / "data" / "chat" / "sess" / "runs" / "x1").is_dir()
    assert _all_accepted(fake_s, 4)
    assert (single_dir / "data" / "chat" / "sess" / "figures").exists()
    assert _digest(folder) == before

    cmp_dir = tmp_path / "cmp"
    cmp_dir.mkdir()
    c, fake_c = compare_session_with_profiles(
        cmp_dir,
        [
            tool_response([cmp_rerun(tumour="B", settings=GAIN_15)]),
            done,
            tool_response([draw(run="x1", figure="fig2")]),
            done,
            tool_response([draw()]),
            done,
        ],
    )
    watched = [cmp_dir / "CANARY-CMP-A", cmp_dir / "CANARY-CMP-B", cmp_dir / "cmp"]
    before_cmp = [_digest(f) for f in watched]
    assert all(before_cmp)
    for q in ("Re-run B", "Draw the re-run", "Draw it"):
        c.ask(q)
    assert (cmp_dir / "data" / "chat" / "sess" / "runs" / "x1").is_dir()
    assert (cmp_dir / "data" / "chat" / "sess" / "figures").is_dir()
    assert _all_accepted(fake_c, 3)
    assert [_digest(f) for f in watched] == before_cmp
