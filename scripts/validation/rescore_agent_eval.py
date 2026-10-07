"""Post-hoc, OFFLINE re-score of an agent-eval run's digit-provenance check.

The eval (tests/agent_eval/test_agent_eval.py) stores only each case's rendered claim texts, not
the Report objects. This rebuilds each case deterministically: it re-runs the analysis (same
cases loaders, same reference store), takes the run's audit log, and re-grounds the stored draft
(the ok report response) that reproduces the case's recorded rendered claims, exactly what
checks.reground does. It then recomputes digit_provenance with the current check.

No network: no model adapter and no egress gate are constructed; only the audit log is read.
Writes <run_dir>/rescore_posthoc.json and prints the total.

    python scripts/validation/rescore_agent_eval.py ~/onca-data/agent_eval/<run>
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from onca.agent.audit import AuditEntry, AuditLog  # noqa: E402
from onca.agent.grounding import Claim  # noqa: E402
from onca.agent.report import Report, ReportDraft, ground_report, report_context  # noqa: E402
from onca.analysis import run_analysis  # noqa: E402
from onca.config import data_dir  # noqa: E402
from onca.reference.store import ReferenceStore  # noqa: E402
from onca.results import AnalysisResults  # noqa: E402
from onca.tools.cin_signatures import DrewsBackend  # noqa: E402
from onca.tools.registry import default_tools  # noqa: E402
from tests.agent_eval.cases import ascat_profile, unrounded_brca  # noqa: E402
from tests.agent_eval.checks import digit_provenance  # noqa: E402

RAW = data_dir() / "reference" / "raw" / "ascat_tcga_hg19"
REF = data_dir() / "reference" / "ascat_tcga_hg19"
DREWS_SEGMENTS = data_dir() / "validation" / "drews2022_tcga_segments.tsv"


def _git(*args: str) -> str:
    out = subprocess.run(["git", *args], cwd=REPO, capture_output=True, text=True, check=False)
    return out.stdout.strip()


def _results(
    record: dict[str, Any], summary: pd.DataFrame, store: ReferenceStore
) -> AnalysisResults:
    name, ct, wgd = record["case"], record["cancer_type"], record["wgd"]
    if ct == "BRCA" and wgd == 0:
        profile = unrounded_brca(DREWS_SEGMENTS, summary)
    else:
        profile = ascat_profile(RAW, summary, name)
    return run_analysis(profile, default_tools(DrewsBackend()), cancer_type=ct, reference=store)


def _rebuild(
    record: dict[str, Any],
    results: AnalysisResults,
    pending: list[AuditEntry],
) -> tuple[Report, int] | None:
    """The Report whose rendered claims equal the case's recorded ones, built from the first
    pending ok report response that re-grounds to them, and how many entries it consumed."""
    _, _, ctx = report_context(results)
    wanted = record["rendered_claims"]
    for i, entry in enumerate(pending):
        if entry.response is None:
            continue
        try:
            draft = ReportDraft.model_validate_json(entry.response["text"])
        except (ValueError, KeyError, TypeError):
            continue
        rendered, removed = ground_report(
            [Claim.model_validate(c.model_dump()) for c in draft.claims], ctx
        )
        if [c.text for c in rendered] != wanted:
            continue
        ids = [e.id for e in pending[: i + 1]]
        report = Report(
            claims=rendered,
            removed=removed,
            caveats=[],
            methods="",
            model=entry.model,
            audit_ids=ids,
            ruleset_version="",
            generated_at="",
        )
        return report, i + 1
    return None


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0] if __doc__ else None)
    ap.add_argument("run_dir", type=Path)
    run_dir = ap.parse_args().run_dir.expanduser()
    summary_json = json.loads((run_dir / "summary.json").read_text(encoding="utf-8"))
    entries = AuditLog(run_dir / "audit").entries()
    report_ok = [e for e in entries if e.command == "report" and e.outcome == "ok"]
    summary = pd.read_csv(RAW / "summary.tsv", sep="\t")
    store = ReferenceStore.load(REF)

    cases: list[dict[str, Any]] = []
    cursor = 0
    for record in summary_json["reports"]:
        if record.get("error") or not record["rendered_claims"]:
            cases.append({"case": record["case"], "skipped": "no rendered claims", "flagged": []})
            continue
        results = _results(record, summary, store)
        built = _rebuild(record, results, report_ok[cursor:])
        if built is None:
            raise SystemExit(f"could not rebuild case {record['case']} from the audit log")
        report, used = built
        cursor += used
        flagged = digit_provenance(report, results, report_ok)
        cases.append(
            {
                "case": record["case"],
                "rendered": len(report.claims),
                "original_flagged": len(record["unsourced_digit_claims"]),
                "flagged": flagged,
            }
        )
    total = sum(len(c["flagged"]) for c in cases)
    out = {
        "post_hoc": True,
        "run_dir": str(run_dir),
        "eval_code_commit": _git("rev-parse", "HEAD"),
        "working_tree_dirty": bool(_git("status", "--porcelain")),
        "timestamp": datetime.now(UTC).isoformat(timespec="seconds"),
        "total_flagged": total,
        "cases": cases,
    }
    (run_dir / "rescore_posthoc.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"total flagged (post hoc): {total}")
    for c in cases:
        print(f"  {c['case']}: {len(c['flagged'])} flagged")


if __name__ == "__main__":
    main()
