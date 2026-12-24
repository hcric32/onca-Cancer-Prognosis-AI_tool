"""The saved analyses and comparisons under ONCA_DATA_DIR, found by folder name only."""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path

from fastapi import HTTPException
from pydantic import ValidationError

from onca.agent.egress import IMPORTED_FILE
from onca.compare.model import ComparisonFile
from onca.compare.output import read_comparison
from onca.compare.tumourset import CompareError
from onca.qc import shown_level
from onca.results import read_results
from onca.ui.app import UiSettings

NAME = re.compile(r"^[A-Za-z0-9._-]{1,120}$")


def safe_name(name: str) -> str:
    """The name if it is one plain path component, else a 404 (no route takes a path)."""
    if name in (".", "..") or not NAME.fullmatch(name):
        raise HTTPException(status_code=404)
    return name


BADGE_TEXT = {"passes": "passes", "passes_with_warnings": "passes with warnings", "fails": "fails"}


# Written beside results.json when an analysis is opened from a zip.
IMPORTED_NOTE = (
    "This {what} opened from a results file, and Onca cannot tell who wrote it. Its written "
    "sentences are not sent to the model, but its numbers and calls are. Go on only if you trust "
    "where the file came from."
)


def was_imported(results_path: Path) -> bool:
    return (results_path.parent / IMPORTED_FILE).is_file()


def quality_badge(level: str | None) -> str:
    return BADGE_TEXT.get(level or "", "not checked")


@dataclass(frozen=True)
class AnalysisEntry:
    name: str
    path: Path
    sample_label: str
    cancer_type: str | None
    build: str
    onca_version: str
    created: str
    has_evidence: bool
    quality: str = "not checked"  # the verdict badge text


@dataclass(frozen=True)
class ComparisonEntry:
    name: str
    path: Path
    labels: list[str]
    created: str
    stale: str | None


@dataclass(frozen=True)
class Library:
    analyses: list[AnalysisEntry] = field(default_factory=list)
    comparisons: list[ComparisonEntry] = field(default_factory=list)
    skipped: int = 0
    bad_names: list[str] = field(default_factory=list)  # saved, but NAME refuses the folder name


def analyses_dir(settings: UiSettings) -> Path:
    return settings.data_dir / "analyses"


def comparisons_dir(settings: UiSettings) -> Path:
    return settings.data_dir / "comparisons"


def _mtime_stamp(folder: Path) -> str:
    return datetime.fromtimestamp(folder.stat().st_mtime, UTC).isoformat(timespec="seconds")


def _stamp(created_at: str, folder: Path) -> str:
    try:
        datetime.fromisoformat(created_at)
    except ValueError:
        return _mtime_stamp(folder)
    return created_at


def _local_day(stamp: str) -> str:
    """The date of a saved time on this computer's clock, as in the folder names."""
    when = datetime.fromisoformat(stamp)
    try:
        return (when.astimezone() if when.tzinfo else when).date().isoformat()
    except (OverflowError, ValueError, OSError):  # a year no clock can convert
        return stamp[:10]


def _analysis(folder: Path) -> tuple[str, AnalysisEntry]:
    path = folder / "results.json"
    results = read_results(path)
    stamp = _stamp(results.created_at, folder)
    entry = AnalysisEntry(
        name=folder.name,
        path=path,
        sample_label=results.sample_label,
        cancer_type=results.cancer_type,
        build=str(results.build),
        onca_version=results.onca_version,
        created=_local_day(stamp),
        has_evidence=(folder / "evidence" / "manifest.json").is_file(),
        quality=quality_badge(shown_level(results.qc)),
    )
    return stamp, entry


def _stale_reason(cf: ComparisonFile) -> str | None:
    """Why the comparison no longer matches its tumours' results files, else None."""
    for ref in cf.tumours:
        try:
            data = Path(ref.results).read_bytes()
        except OSError:
            return f"{ref.label}: its results file is no longer at {ref.results}."
        if hashlib.sha256(data).hexdigest() != ref.results_sha256:
            return (
                f"{ref.label}: its results changed since the comparison was made; "
                "re-run onca compare."
            )
    return None


def _comparison(folder: Path) -> tuple[str, ComparisonEntry]:
    path = folder / "comparison.json"
    cf = read_comparison(path)
    stale = _stale_reason(cf)
    stamp = _stamp(cf.created_at, folder)
    entry = ComparisonEntry(
        name=folder.name,
        path=path,
        labels=[t.label for t in cf.tumours],
        created=_local_day(stamp),
        stale=stale,
    )
    return stamp, entry


def _folders(parent: Path, file: str) -> tuple[list[Path], list[str]]:
    """The folders with a usable name, and the names of the others that hold a saved `file`."""
    try:
        found = sorted(p for p in parent.iterdir() if p.is_dir())
        bad = [p.name for p in found if not NAME.fullmatch(p.name) and (p / file).is_file()]
        return [p for p in found if NAME.fullmatch(p.name)], bad
    except OSError:
        return [], []


def load_library(settings: UiSettings) -> Library:
    skipped = 0
    found_a: list[tuple[str, AnalysisEntry]] = []
    folders, bad_names = _folders(analyses_dir(settings), "results.json")
    for folder in folders:
        try:
            found_a.append(_analysis(folder))
        except (OSError, ValueError, ValidationError):
            skipped += 1
    found_c: list[tuple[str, ComparisonEntry]] = []
    folders, bad = _folders(comparisons_dir(settings), "comparison.json")
    for folder in folders:
        try:
            found_c.append(_comparison(folder))
        except (OSError, ValueError, ValidationError, CompareError):
            skipped += 1
    found_a.sort(key=lambda s: (s[0], s[1].name), reverse=True)
    found_c.sort(key=lambda s: (s[0], s[1].name), reverse=True)
    return Library([e for _, e in found_a], [e for _, e in found_c], skipped, bad_names + bad)


def list_analyses(settings: UiSettings) -> list[AnalysisEntry]:
    return load_library(settings).analyses


def list_comparisons(settings: UiSettings) -> list[ComparisonEntry]:
    return load_library(settings).comparisons


def analysis_by_name(settings: UiSettings, name: str) -> AnalysisEntry:
    folder = analyses_dir(settings) / safe_name(name)
    try:
        return _analysis(folder)[1]
    except (OSError, ValueError, ValidationError) as exc:
        raise HTTPException(status_code=404) from exc


def comparison_by_name(settings: UiSettings, name: str) -> ComparisonEntry:
    folder = comparisons_dir(settings) / safe_name(name)
    try:
        return _comparison(folder)[1]
    except (OSError, ValueError, ValidationError, CompareError) as exc:
        raise HTTPException(status_code=404) from exc
