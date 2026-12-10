"""Render the report from an existing analysis with no model call (structural check).

    python scripts/render_report_offline.py <analysis_dir> <out_dir>

Reads <analysis_dir>/results.json, <analysis_dir>/evidence and <analysis_dir>/report/report.json.
Keeps only the old report's `summary` claims, re-grounds them against the current context and
drops the rest, then writes <out_dir>/report.md and report.html. A dev tool: it checks
structure, not the model.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

from onca.agent.grounding import Claim
from onca.agent.report import (
    Report,
    evidence_sha256,
    ground_report,
    render_html,
    render_markdown,
    report_context,
    report_document,
)
from onca.evidence.bundle import read_bundle
from onca.results import read_results


def main(analysis_dir: Path, out_dir: Path) -> None:
    results_path = analysis_dir / "results.json"
    results = read_results(results_path)
    bundle = read_bundle(analysis_dir / "evidence", results_path)
    old = json.loads((analysis_dir / "report" / "report.json").read_text(encoding="utf-8"))

    claims = [
        Claim(section=c["section"], kind=c["kind"], text=c["text"], citations=c["citations"])
        for c in old["claims"]
        if c["section"] == "summary"
    ]
    _, _, ctx = report_context(results, bundle)
    rendered, removed = ground_report(claims, ctx)
    report = Report(
        claims=rendered,
        removed=removed,
        caveats=old.get("caveats", []),
        methods=old.get("methods", ""),
        model=old.get("model", "offline"),
        audit_ids=old.get("audit_ids", []),
        ruleset_version=old.get("ruleset_version", ""),
        generated_at=old.get("generated_at", ""),
        evidence_sha256=evidence_sha256(bundle),
    )
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "report.md").write_text(render_markdown(report, results, bundle), encoding="utf-8")
    doc = report_document(report, results, bundle)
    (out_dir / "report.html").write_text(render_html(doc), encoding="utf-8")
    print(
        f"{analysis_dir.name}: kept {len(rendered)} summary claims of {len(claims)}; "
        f"removed {len(removed)}"
    )
    for r in removed:
        print(f"  removed: {r.reason}: {r.claim.text[:90]}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: render_report_offline.py <analysis_dir> <out_dir>")
    main(Path(sys.argv[1]), Path(sys.argv[2]))
