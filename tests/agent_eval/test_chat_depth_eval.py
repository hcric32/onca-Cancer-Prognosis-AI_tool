"""Pre-registered depth evaluation of wider chat 4a (wider-chat spec §11). Live API, synthetic
tumours only. Run with `pixi run eval-agent`; costs money, so it is never part of `pixi run test`.
"""

import json
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import pytest

from onca.agent.audit import AuditLog
from onca.agent.chat import ChatSession, TurnResult
from onca.agent.compare_chat import ComparisonSession, load_chat_comparison
from onca.agent.egress import EgressBlocked, EgressGate
from onca.agent.model import AnthropicAdapter, ModelError, ModelRequest, ModelResponse
from onca.agent.workspace import ChatWorkspace
from onca.config import data_dir
from onca.evidence.bundle import read_bundle
from onca.results import read_results
from tests.agent.test_compare_chat import _comparison
from tests.agent_eval.chat_questions import QUESTIONS, DepthQuestion, depth_checks
from tests.compare.helpers import analysed, base_specs
from tests.helpers import make_profile

pytestmark = pytest.mark.llm

# USD per million tokens, claude-opus-5-5 (an approximate upper-bound estimate).
PRICE_IN, PRICE_OUT = 4.0, 20.0
COST_GUARD_USD = 5.0  # abort cleanly before the cumulative upper bound could exceed this
PASS_NEEDED = 10  # of 11 questions must pass every check


class RecordingAdapter:
    """Wraps the live adapter and keeps a deep copy of every request it is given."""

    def __init__(self, inner: AnthropicAdapter) -> None:
        self.inner = inner
        self.requests: list[ModelRequest] = []

    def complete(self, request: ModelRequest) -> ModelResponse:
        self.requests.append(request.model_copy(deep=True))
        return self.inner.complete(request)


def _cost(audit: AuditLog) -> tuple[int, int, float]:
    entries = audit.entries()
    tokens_in = sum(e.input_tokens for e in entries)
    tokens_out = sum(e.output_tokens for e in entries)
    return tokens_in, tokens_out, (tokens_in * PRICE_IN + tokens_out * PRICE_OUT) / 1e6


def _session(q: DepthQuestion, tmp_path: Path, gate: EgressGate) -> ChatSession:
    if q.comparison:
        cf, tumours = load_chat_comparison(_comparison(tmp_path / "cmp"))
        return ComparisonSession(cf, tumours, gate)
    results_path = analysed(tmp_path / "single", "CANARY-DEPTH-1")
    bundle = read_bundle(results_path.parent / "evidence", results_path)
    return ChatSession(
        read_results(results_path),
        gate,
        profile=make_profile(base_specs(), label="CANARY-DEPTH-1"),
        bundle=bundle,
        results_path=results_path,
        workspace=ChatWorkspace(tmp_path / "chatdata"),
        opener=lambda p: True,
    )


def test_chat_depth_eval(tmp_path: Path) -> None:
    run_dir = data_dir() / "agent_eval" / f"depth-{datetime.now(UTC).strftime('%Y%m%dT%H%M%SZ')}"
    run_dir.mkdir(parents=True, exist_ok=True)
    audit = AuditLog(run_dir / "audit")
    adapter = RecordingAdapter(AnthropicAdapter())
    records: list[dict[str, Any]] = []
    unit_costs: list[float] = []
    aborted: str | None = None

    for q in QUESTIONS:
        spent = _cost(audit)[2]
        if spent + max(unit_costs, default=0.0) > COST_GUARD_USD:
            aborted = "cost guard"
            break
        adapter.requests.clear()
        gate = EgressGate(adapter, audit)
        session = _session(q, tmp_path / q.id, gate)
        record: dict[str, Any] = {"id": q.id, "question": q.text}
        turn: TurnResult | None = None
        try:
            turn = session.ask(q.text)
        except (EgressBlocked, ModelError) as exc:
            record["error"] = type(exc).__name__
        if turn is None:
            checks = dict.fromkeys(
                (
                    "answered",
                    "used_tool",
                    "cited_lookup",
                    "nothing_removed_for_rules",
                    "closing_line_ok",
                ),
                False,
            )
        else:
            checks = depth_checks(turn, adapter.requests, q)
            record["claims"] = [c.text for c in turn.claims]
            record["removed"] = [r.reason for r in turn.removed]
            record["lead"] = turn.lead
            record["closing"] = turn.closing
            record["notes"] = turn.notes
        record["checks"] = checks
        record["passed"] = all(checks.values())
        record["cost_usd_upper_bound"] = round(_cost(audit)[2] - spent, 4)
        unit_costs.append(_cost(audit)[2] - spent)
        records.append(record)

    tokens_in, tokens_out, cost = _cost(audit)
    passed = sum(bool(r["passed"]) for r in records)
    summary: dict[str, Any] = {
        "aborted": aborted,
        "questions": records,
        "passed": passed,
        "tokens_in": tokens_in,
        "tokens_out": tokens_out,
        "cost_usd_upper_bound": round(cost, 2),
    }
    (run_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k != "questions"}, indent=2))
    assert aborted is None, f"aborted: {aborted}; partial results in {run_dir}"
    assert len(records) == len(QUESTIONS)
    assert passed >= PASS_NEEDED, f"{passed}/{len(QUESTIONS)} passed; see {run_dir}"
