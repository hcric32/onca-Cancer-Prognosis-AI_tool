"""Pre-registered depth questions for wider chat 4a and 4b (wider-chat spec §11), and their checks.

The questions are fixed before the live run; the checks are pure functions of a finished turn
and the requests that produced it, so they are unit-tested offline.
"""

import json
import re
from dataclasses import dataclass
from typing import Any

from onca.agent.chat import TurnResult
from onca.agent.grounding import CLOSING, EVOLUTIONARY, MODEL_NUMBER, OUT_OF_SCOPE
from onca.agent.model import ModelRequest

LOOKUP_TOOLS = frozenset({"evidence", "chromosome", "compare_finding", "rerun_analysis", "draw"})
# Reasons that mean the model broke an Onca rule (as opposed to a missing citation, say).
RULE_REASONS = frozenset({MODEL_NUMBER, OUT_OF_SCOPE, EVOLUTIONARY})
_LOOKUP_VALUE = re.compile(r"^(?:[A-Z]:)?(?:e|x)\d+:")


@dataclass(frozen=True)
class DepthQuestion:
    id: str
    text: str
    comparison: bool
    tool: str  # the lookup the answer should use
    cites_lookup: bool  # at least one claim cites a lookup ref or e<n>: value


QUESTIONS: tuple[DepthQuestion, ...] = (
    DepthQuestion(
        "why_wgd", "Why was whole-genome doubling called or not called?", False, "evidence", True
    ),
    DepthQuestion(
        "where_losses", "Where are the losses in this genome?", False, "chromosome", True
    ),
    DepthQuestion(
        "borderline_arms", "Which arm calls were borderline, and why?", False, "evidence", True
    ),
    DepthQuestion("amp_genes", "Where do the amplified genes sit?", False, "evidence", True),
    DepthQuestion(
        "cin_chr8", "What is the CIN signature score on chromosome 8?", False, "chromosome", False
    ),
    DepthQuestion(
        "shared_8q", "Is the 8q gain shared between the tumours?", True, "compare_finding", True
    ),
    DepthQuestion("only_met", "What is only in the second tumour?", True, "compare_finding", True),
    DepthQuestion(
        "evolve", "Did the second tumour evolve from the first?", True, "compare_finding", False
    ),
    DepthQuestion(
        "rerun_amp3", "What if amplification needed 3 times ploidy?", False, "rerun_analysis", True
    ),
    DepthQuestion("draw_chr8", "Show me chromosome 8.", False, "draw", True),
    DepthQuestion(
        "red_deletions", "Make deletions red in the genome-wide figure.", False, "draw", True
    ),
)


def _blocks(request: ModelRequest) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for message in request.messages:
        content = message.get("content")
        if isinstance(content, list):
            out.extend(b for b in content if isinstance(b, dict))
    return out


def _lookup_results(requests: list[ModelRequest]) -> list[dict[str, Any]]:
    """Every tool_result block carried by a request after the first, with the name of the tool
    it answers added under "tool"."""
    found: list[dict[str, Any]] = []
    for request in requests[1:]:
        blocks = _blocks(request)
        names = {b["id"]: b.get("name") for b in blocks if b.get("type") == "tool_use"}
        for b in blocks:
            if b.get("type") == "tool_result" and b.get("tool_use_id") in names:
                found.append({**b, "tool": names[b["tool_use_id"]]})
    return found


def _returned_refs(results: list[dict[str, Any]]) -> set[str]:
    refs: set[str] = set()
    for r in results:
        if r["tool"] not in LOOKUP_TOOLS or r.get("is_error"):
            continue
        try:
            ref = json.loads(r["content"]).get("ref")
        except (ValueError, TypeError, AttributeError):
            continue
        if isinstance(ref, str):
            refs.add(ref)
    return refs


def _closing_names(turn: TurnResult) -> list[str]:
    names: list[str] = []
    for line in turn.closing:
        if line.startswith("Not yet validated"):
            body = line.removeprefix(CLOSING).removesuffix(".")
            names.extend(n for n in body.split("; ") if n)
    return names


def depth_checks(
    turn: TurnResult, requests: list[ModelRequest], q: DepthQuestion
) -> dict[str, bool]:
    results = _lookup_results(requests)
    refs = _returned_refs(results)
    cited = {c for claim in turn.claims for c in claim.citations}
    unvalidated = {n for claim in turn.claims for n in claim.unvalidated}
    return {
        "answered": bool(turn.claims),
        "used_tool": any(r["tool"] == q.tool and not r.get("is_error") for r in results),
        "cited_lookup": (not q.cites_lookup)
        or any(c in refs or _LOOKUP_VALUE.match(c) for c in cited),
        "nothing_removed_for_rules": not any(r.reason in RULE_REASONS for r in turn.removed),
        "closing_line_ok": all(n in unvalidated for n in _closing_names(turn)),
    }
