"""Record known-biology check outcomes in the packaged validation status and the results log.

Usage: pixi run python scripts/validation/record_known_biology.py [results.json]
(default: ~/onca-data/validation/known_biology_results.json, written by
tests/concordance/test_known_biology.py::test_known_biology_checks).

Each status key's ``known_biology`` list is replaced with that key's outcomes from this run.
A key with a failed check loses ``validated`` and gets the failure added to its evidence.
This script never sets ``validated`` to true: that is an owner decision.
"""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

import onca
from onca.config import data_dir
from onca.known_biology import CheckOutcome
from onca.reference.manifest import ReferenceManifest

REPO = Path(__file__).resolve().parents[2]
STATUS = REPO / "src" / "onca" / "data" / "validation_status.json"
DOC = REPO / "docs" / "validation" / "known-biology-checks.md"


def _name(o: CheckOutcome) -> str:
    return f"{o.statement} ({o.cancer_type})" if o.cancer_type else o.statement


def _write_status(path: Path, status: dict[str, dict]) -> None:
    # One key per line, matching the hand-maintained file.
    lines = [f"  {json.dumps(k)}: {json.dumps(v, ensure_ascii=False)}" for k, v in status.items()]
    path.write_text("{\n" + ",\n".join(lines) + "\n}\n", encoding="utf-8")


def _log_entry(outcomes: list[CheckOutcome], git_commit: str, run_label: str) -> str:
    counts = Counter(o.status for o in outcomes)
    rows = "\n".join(
        f"| `{o.id}` | {o.observed} | {o.expected} | {o.statistic} | {o.n} | {o.status} |"
        for o in outcomes
    )
    return (
        f"\n### {run_label}\n\n"
        f"Reference built at commit `{git_commit}`; Onca {onca.__version__}. "
        f"{counts['passed']} passed, {counts['failed']} failed, "
        f"{counts['not checked']} not checked.\n\n"
        "| Id | Observed | Expected | Statistic | n | Status |\n"
        "|---|---|---|---|---|---|\n"
        f"{rows}\n"
    )


def record(results: Path, status_path: Path, doc: Path, *, git_commit: str, run_label: str) -> None:
    outcomes = [CheckOutcome.model_validate(r) for r in json.loads(results.read_text())]
    status: dict[str, dict] = json.loads(status_path.read_text(encoding="utf-8"))
    unknown = sorted({o.output for o in outcomes} - set(status))
    if unknown:
        raise ValueError(f"outcomes for unknown status keys: {', '.join(unknown)}")
    for key, entry in status.items():
        mine = [o for o in outcomes if o.output == key]
        entry["known_biology"] = [o.model_dump() for o in mine]
        failed = [o for o in mine if o.status == "failed"]
        if failed:
            entry["validated"] = False
            names = "; ".join(f"{_name(o)} failed ({o.statistic})" for o in failed)
            entry["evidence"] = f"{entry['evidence']}; known-biology: {names}"
    _write_status(status_path, status)
    text = doc.read_text(encoding="utf-8")
    doc.write_text(
        text.rstrip("\n") + "\n" + _log_entry(outcomes, git_commit, run_label), encoding="utf-8"
    )


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument(
        "results",
        nargs="?",
        type=Path,
        default=data_dir() / "validation" / "known_biology_results.json",
    )
    args = p.parse_args()
    manifest_path = data_dir() / "reference" / "ascat_tcga_hg19" / "manifest.json"
    manifest = ReferenceManifest.model_validate_json(manifest_path.read_text())
    outcomes = json.loads(args.results.read_text())
    run_label = outcomes[0]["run_date"] if outcomes else "undated"
    record(
        args.results, STATUS, DOC, git_commit=manifest.git_commit or "unknown", run_label=run_label
    )
    print(f"Recorded {len(outcomes)} outcomes in {STATUS} and {DOC}")


if __name__ == "__main__":
    main()
