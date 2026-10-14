"""Chat never writes saved files (wider-chat spec §1, §12)."""

import hashlib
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
    assert "evidence/manifest.json" in before or any(k.startswith("evidence") for k in before)
    results = read_results(results_path)
    bundle = read_bundle(folder / "evidence", results_path)
    calls = [
        ToolCall(id="1", name="evidence", input={"finding": "wgd", "tumour": None}),
        ToolCall(id="2", name="chromosome", input={"chromosome": "11", "tumour": None}),
    ]
    fake = FakeModel([tool_response(calls), text_response(answer_json(claim("Done.", ["r1"])))])
    ChatSession(results, EgressGate(fake, AuditLog(tmp_path / "audit")), bundle=bundle).ask("Go")
    assert _digest(folder) == before
