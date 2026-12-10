"""Render the report from an existing analysis with no model call (structural check).

    python scripts/render_report_offline.py <analysis_dir> <out_dir> [--report-json <path>]

Reads <analysis_dir>/results.json, <analysis_dir>/evidence and <analysis_dir>/report/report.json.
Keeps only the old report's `summary` claims, re-grounds them against the current context and
drops the rest, then writes <out_dir>/report.md and report.html. A dev tool: it checks
structure, not the model.

With --report-json, that file is read as a current report.json (already grounded, with its
links) and rendered as it is, keeping every model line; it must match this evidence bundle.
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


def render_current(analysis_dir: Path, out_dir: Path, report_json: Path) -> None:
    """Render a current report.json (model lines kept) against the analysis's bundle."""
    results_path = analysis_dir / "results.json"
    results = read_results(results_path)
    bundle = read_bundle(analysis_dir / "evidence", results_path)
    report = Report.model_validate_json(report_json.read_text(encoding="utf-8"))
    if report.evidence_sha256 != evidence_sha256(bundle):
        sys.exit(f"{report_json} was written from different evidence; not rendered")
    out_dir.mkdir(parents=True, exist_ok=True)
    doc = report_document(report, results, bundle)
    (out_dir / "report.md").write_text(render_markdown(report, results, bundle), encoding="utf-8")
    (out_dir / "report.html").write_text(render_html(doc), encoding="utf-8")
    print(f"{analysis_dir.name}: rendered {len(report.claims)} model lines from {report_json}")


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
    args = sys.argv[1:]
    if len(args) == 4 and args[2] == "--report-json":
        render_current(Path(args[0]), Path(args[1]), Path(args[3]))
    elif len(args) == 2:
        main(Path(args[0]), Path(args[1]))
    else:
        sys.exit("usage: render_report_offline.py <analysis_dir> <out_dir> [--report-json <path>]")
