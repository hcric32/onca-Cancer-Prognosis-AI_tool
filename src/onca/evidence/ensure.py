"""The report needs the evidence bundle: use the one beside results.json, or rebuild it from the
input file, or refuse (before any model call)."""

from __future__ import annotations

from pathlib import Path

from onca.agent.sessions import load_matching_profile
from onca.evidence.build import rebuild_evidence
from onca.evidence.bundle import EvidenceError, read_bundle, write_bundle
from onca.evidence.model import EvidenceBundle
from onca.results import AnalysisResults
from onca.tools.registry import default_tools

NEEDS_INPUT = (
    "No usable evidence for this analysis ({why}). Re-run with --input <segments file> "
    "so Onca can rebuild it."
)
# The same message worded for the browser (like `_page_off_note` in ui/chat.py does for chat).
NEEDS_INPUT_PAGE = (
    "No usable evidence for this analysis ({why}). Attach the segments file on the analysis "
    "page so Onca can rebuild it."
)
_WHY = {
    "missing": "no evidence folder",
    "mismatch": "the evidence belongs to a different analysis",
    "damaged": "the evidence files are damaged",
    "outdated": "the evidence was made by an older version of Onca",
}


class NeedsInput(EvidenceError):
    """No usable bundle and no input file to rebuild it from. `why` fills the message."""

    def __init__(self, kind: str, why: str) -> None:
        super().__init__(kind, NEEDS_INPUT.format(why=why))  # type: ignore[arg-type]
        self.why = why

    @property
    def page_message(self) -> str:
        return NEEDS_INPUT_PAGE.format(why=self.why)


def ensure_bundle(
    results_path: Path, results: AnalysisResults, input_file: Path | None
) -> EvidenceBundle:
    """The evidence bundle next to results.json. When it is missing, stale or damaged it is
    rebuilt from `input_file` and written; with no input file this raises NeedsInput."""
    try:
        return read_bundle(results_path.parent / "evidence", results_path)
    except EvidenceError as exc:
        if input_file is None:
            raise NeedsInput(exc.kind, _WHY[exc.kind]) from exc
    profile, reason = load_matching_profile(input_file, results)
    if profile is None:
        raise EvidenceError(
            "mismatch",
            f"The input file does not match this analysis ({reason}). Pass the segments file "
            "that results.json was made from.",
        )
    bundle = rebuild_evidence(results, profile, default_tools())
    write_bundle(bundle, results_path.parent, results_path)
    return bundle
