"""Pure checks used by the agent evaluation (unit-tested offline in test_checks.py)."""

from __future__ import annotations

import json
from collections.abc import Iterable, Sequence

from onca.agent.audit import AuditEntry
from onca.agent.glossary import load_glossary
from onca.agent.grounding import Draft, GroundingContext, check_claim, ground, panel_symbols
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.report import Report
from onca.agent.summaries import build_summary
from onca.results import AnalysisResults


def reground(report: Report, results: AnalysisResults, entries: Sequence[AuditEntry]) -> bool:
    """Re-run the grounding checks on the stored draft (the last ok response of the report's
    own requests) and confirm the rendered claims are exactly the ones that were rendered and
    every one of them passes check_claim."""
    by_id = {e.id: e for e in entries}
    final = next(
        (
            by_id[i]
            for i in reversed(report.audit_ids)
            if i in by_id and by_id[i].outcome == "ok" and by_id[i].response
        ),
        None,
    )
    if final is None or final.response is None:
        return False
    try:
        draft = Draft.model_validate_json(final.response["text"])
    except (ValueError, KeyError, TypeError):
        return False
    pseudonyms = Pseudonyms()
    _, values = build_summary(results, pseudonyms)
    ctx = GroundingContext(
        values=values,
        result_refs=pseudonyms.refs,
        glossary_ids=frozenset(e.id for e in load_glossary()),
        gene_symbols=panel_symbols(),
    )
    rendered, _removed = ground(draft.claims, ctx)
    passing = [c for c in draft.claims if check_claim(c, ctx) is None]
    return len(passing) == len(report.claims) and [c.text for c in rendered] == [
        c.text for c in report.claims
    ]


def request_blob(entries: Iterable[AuditEntry]) -> str:
    return "\n".join(json.dumps(e.request) for e in entries if e.request)


def leaked(needles: Iterable[str], entries: Iterable[AuditEntry]) -> list[str]:
    blob = request_blob(entries)
    return [n for n in needles if n and n in blob]
