"""Record independent-reference check outcomes in the packaged validation status and the
results log.

Usage: pixi run python scripts/validation/record_independent_reference.py [results.json]
(default: ~/onca-data/validation/independent_reference_results.json, written by
tests/concordance/test_independent_reference.py, with doubling_disagreement.tsv beside it).

Each outcome becomes a recorded check (kind "independent_reference") on its output's status
key, replacing a check with the same id and carrying the registry's approval commit. Each
touched key's ``validated`` is then recomputed. Its recorded checks support validation when no
known-biology check failed, no counting check blocks (failed without an owner exception) or was
not checked, and at least one non-superseded counting check passed (or has an owner exception);
reported-only checks never validate a key on their own. A key that was validated stays so only
while its checks support it. A key that was not validated becomes validated only when its
checks support it and its old "not validated" was explained by recorded checks alone: its
evidence said no check existed yet, or its old checks did not support validation. A key held
back for a reason found only in its evidence text (say, outside the validated input) is never
flipped; the script prints it for review by hand, and prints every change of ``validated``.
Each outcome is added to the key's evidence, and a dated results table is appended to
docs/validation/independent-reference-checks.md.
"""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path
from typing import Any

import pandas as pd

import onca
from onca.config import data_dir
from onca.independent_reference import IndependentReferenceCheck, IROutcome, load_ir_checks
from onca.validation_status import (
    FeatureStatus,
    RecordedCheck,
    blocking_checks,
    unchecked_checks,
)

REPO = Path(__file__).resolve().parents[2]
STATUS = REPO / "src" / "onca" / "data" / "validation_status.json"
DOC = REPO / "docs" / "validation" / "independent-reference-checks.md"
DISAGREEMENT_FILE = "doubling_disagreement.tsv"
MATCHING_FILE = "independent_reference_matching.json"
# The focal-region run (tests/concordance/test_region_reference.py) writes its own sidecar files.
REGION_RESULTS_FILE = "region_reference_results.json"
REGION_DISAGREEMENT_FILE = "region_disagreement.tsv"
REGION_MATCHING_FILE = "region_reference_matching.json"
EMPTY_LOG = "*(Empty until the first run.)*"
# Evidence text that only said no check existed yet; replaced, not appended to.
NO_CHECK_EVIDENCE = "no pre-registered check covers this feature"


def _write_status(path: Path, status: dict[str, dict[str, Any]]) -> None:
    # One key per line, matching the hand-maintained file.
    lines = [f"  {json.dumps(k)}: {json.dumps(v, ensure_ascii=False)}" for k, v in status.items()]
    path.write_text("{\n" + ",\n".join(lines) + "\n}\n", encoding="utf-8", newline="\n")


def _statistic(o: IROutcome) -> str:
    parts = [o.statistic]
    if o.coverage is not None:
        parts.append(f"doubling agreement={o.coverage:.3f}")
    if o.median_abs_diff is not None:
        parts.append(f"median |diff|={o.median_abs_diff:.3f}")
    if o.n_matched != o.n:
        parts.append(f"matched n={o.n_matched}")
    if o.reason:
        parts.append(o.reason)
    return "; ".join(parts)


def _to_check(o: IROutcome, run_label: str, approval_commit: str | None = None) -> RecordedCheck:
    return RecordedCheck(
        id=o.id,
        kind="independent_reference",
        statement=o.statement,
        status=o.status,
        statistic=_statistic(o),
        expected=o.expected,
        n=o.n,
        run_date=o.run_date,
        source=f"docs/validation/independent-reference-checks.md, results log {run_label}",
        counts_toward_status=o.counts_toward_status,
        approval_commit=approval_commit,
    )


def _checks_support_validated(entry: FeatureStatus) -> bool:
    """No failed known-biology check, nothing blocking or not checked, and at least one
    counting, non-superseded check that passed or carries an owner exception."""
    if any(o.status == "failed" for o in entry.known_biology):
        return False
    if blocking_checks(entry) or unchecked_checks(entry):
        return False
    return any(
        c.counts_toward_status
        and c.superseded_by is None
        and (c.status == "passed" or c.owner_exception is not None)
        for c in entry.checks
    )


def _false_explained_by_checks(old: FeatureStatus) -> bool:
    """Whether a not-validated key's status is explained by its recorded checks alone."""
    if old.evidence == NO_CHECK_EVIDENCE:
        return True
    return bool(old.checks) and not _checks_support_validated(old)


def _validated(old: FeatureStatus, new: FeatureStatus) -> bool:
    if not _checks_support_validated(new):
        return False
    return old.validated or _false_explained_by_checks(old)


def _evidence_note(outcomes: list[IROutcome], run_label: str) -> str:
    parts = []
    for o in outcomes:
        detail = f"{_statistic(o)}, n={o.n}"
        suffix = "" if o.counts_toward_status else ", reported only"
        parts.append(f"{o.id} {o.status} ({detail}{suffix})")
    return f"independent-reference checks {run_label}: " + "; ".join(parts)


def _display(path: Path) -> str:
    try:
        return "~/" + path.resolve().relative_to(Path.home().resolve()).as_posix()
    except ValueError:
        return path.as_posix()


def _count_rows(tsv: Path) -> int:
    return len(pd.read_csv(tsv, sep="\t"))


def _cell(value: str | None) -> str:
    return "—" if value in (None, "") else str(value).replace("|", "\\|")


def _matching(path: Path) -> str:
    """Rows kept at each matching step per source, when the run wrote them."""
    if not path.exists():
        return ""
    counts: dict[str, dict[str, int]] = json.loads(path.read_text())
    lines = [
        f"- {source}: " + "; ".join(f"{k} {v}" for k, v in steps.items())
        for source, steps in counts.items()
    ]
    return "\nRows kept at each matching step:\n\n" + "\n".join(lines) + "\n"


def _log_entry(
    outcomes: list[IROutcome], run_label: str, disagreements: Path, matching: Path
) -> str:
    counts = Counter(o.status for o in outcomes)
    rows = []
    for o in outcomes:
        bands = "; ".join(f"{b}: {v}" for b, v in o.purity_bands.items()) or None
        mad = None if o.median_abs_diff is None else f"{o.median_abs_diff:.3f}"
        coverage = None if o.coverage is None else f"{o.coverage:.3f}"
        cells = [
            f"`{o.id}`",
            o.status,
            o.statistic,
            o.expected,
            str(o.n_matched),
            str(o.n),
            _cell(mad),
            _cell(coverage),
            _cell(o.agree),
            _cell(o.disagree),
            _cell(bands),
            "yes" if o.counts_toward_status else "no (reported only)",
            _cell(o.reason),
            _cell(o.note),
        ]
        rows.append("| " + " | ".join(cells) + " |")
    versions = sorted({o.onca_version for o in outcomes}) or [onca.__version__]
    n_dis = _count_rows(disagreements)
    return (
        f"\n### {run_label}\n\n"
        f"Onca {', '.join(versions)}. {counts['passed']} passed, {counts['failed']} failed, "
        f"{counts['not checked']} not checked.\n\n"
        "| Id | Status | Statistic | Expected | n matched | n used | Median \\|diff\\| "
        "| Doubling agreement | Agreeing | Disagreeing | Purity bands | Counts | Reason | Note |\n"
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n" + "\n".join(rows) + "\n\n"
        f"Genome-doubling disagreements: {n_dis} tumours (Onca's call on ASCAT input and "
        "ABSOLUTE's differ), "
        f"listed one by one in `{_display(disagreements)}` as caller disagreement on doubling, "
        "not Onca errors.\n" + _matching(matching)
    )


def record(
    results: Path,
    status_path: Path,
    doc: Path,
    *,
    run_label: str,
    disagreements: Path | None = None,
    registry: list[IndependentReferenceCheck] | None = None,
) -> None:
    outcomes = [IROutcome.model_validate(r) for r in json.loads(results.read_text())]
    approvals = {c.id: c.approval_commit for c in (registry or load_ir_checks())}
    status: dict[str, dict[str, Any]] = json.loads(status_path.read_text(encoding="utf-8"))
    unknown = sorted({o.output for o in outcomes} - set(status))
    if unknown:
        raise ValueError(f"outcomes for unknown status keys: {', '.join(unknown)}")
    is_region = results.name == REGION_RESULTS_FILE
    default_tsv = REGION_DISAGREEMENT_FILE if is_region else DISAGREEMENT_FILE
    matching = REGION_MATCHING_FILE if is_region else MATCHING_FILE
    tsv = disagreements if disagreements is not None else results.with_name(default_tsv)
    if not tsv.exists():
        raise FileNotFoundError(f"doubling disagreement listing missing: {tsv}")

    for key in dict.fromkeys(o.output for o in outcomes):
        mine = [o for o in outcomes if o.output == key]
        entry = status[key]
        old = FeatureStatus.model_validate(entry)
        # Other checks are kept exactly as stored; new records always carry
        # counts_toward_status.
        checks: list[dict[str, Any]] = list(entry.get("checks", []))
        for o in mine:
            new = _to_check(o, run_label, approvals.get(o.id)).model_dump(exclude_none=True)
            at = next((i for i, c in enumerate(checks) if c["id"] == o.id), None)
            if at is None:
                checks.append(new)
            else:
                # The run does not know what the check tests; without the tag a failed check
                # would drop out of the labels.
                kept = ("tests", "source_name")
                checks[at] = new | {k: checks[at][k] for k in kept if k in checks[at]}
        entry["checks"] = checks
        updated = FeatureStatus.model_validate(entry)
        entry["validated"] = _validated(old, updated)
        if entry["validated"] != old.validated:
            print(f"{key}: validated {old.validated} -> {entry['validated']}")
        elif not old.validated and _checks_support_validated(updated):
            print(
                f"{key}: kept not validated: its recorded checks pass, but it was held back "
                "for a reason in its evidence, not in recorded checks; review by hand"
            )
        note = _evidence_note(mine, run_label)
        evidence = entry["evidence"]
        entry["evidence"] = note if evidence == NO_CHECK_EVIDENCE else f"{evidence}; {note}"
        entry["date"] = mine[0].run_date

    _write_status(status_path, status)
    text = doc.read_text(encoding="utf-8").replace(EMPTY_LOG + "\n", "").replace(EMPTY_LOG, "")
    doc.write_text(
        text.rstrip("\n")
        + "\n"
        + _log_entry(outcomes, run_label, tsv, results.with_name(matching)),
        encoding="utf-8",
        newline="\n",
    )


def main() -> None:
    p = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    p.add_argument(
        "results",
        nargs="?",
        type=Path,
        default=data_dir() / "validation" / "independent_reference_results.json",
    )
    args = p.parse_args()
    outcomes = json.loads(args.results.read_text())
    run_label = outcomes[0]["run_date"] if outcomes else "undated"
    record(args.results, STATUS, DOC, run_label=run_label)
    print(f"Recorded {len(outcomes)} outcomes in {STATUS} and {DOC}")


if __name__ == "__main__":
    main()
