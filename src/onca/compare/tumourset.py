"""Read the tumours to compare and refuse sets that cannot be compared (spec §3, §8)."""

from __future__ import annotations

import hashlib
import re
import tomllib
from collections.abc import Sequence
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

from onca.evidence.bundle import EvidenceError, read_bundle
from onca.evidence.model import EvidenceBundle, Finding
from onca.genome import to_ucsc
from onca.results import AnalysisResults, read_results

MIN_TUMOURS = 2
_LABEL = re.compile(r"^[A-Za-z0-9][A-Za-z0-9 _.\-]{0,39}$")
LABEL_RULE = (
    "A label is 1 to 40 characters: letters, digits, space, dot, underscore or hyphen, "
    "starting with a letter or digit. Give one with label=path."
)


class CompareError(Exception):
    """The tumours cannot be compared as given; the message is for the user."""


@dataclass(frozen=True)
class Tumour:
    label: str
    results_path: Path
    results: AnalysisResults
    bundle: EvidenceBundle
    sha256: str

    def findings(self) -> dict[str, Finding]:
        return {f.id: f for f in self.bundle.findings}

    def baseline(self) -> int | None:
        """Baseline copy number (rounded ploidy) recorded on the segments, if any."""
        for row in self.bundle.tables.get("segments", []):
            raw = row.get("baseline")
            if raw not in (None, ""):
                return int(float(raw))
        return None


@dataclass(frozen=True)
class TumourSet:
    tumours: tuple[Tumour, ...]
    baseline: str | None
    related: bool

    def pairs(self) -> list[tuple[Tumour, Tumour]]:
        """Baseline against each other tumour, or every pair when there is no baseline."""
        if self.baseline is None:
            return list(combinations(self.tumours, 2))
        base = next(t for t in self.tumours if t.label == self.baseline)
        return [(base, t) for t in self.tumours if t is not base]


def parse_specs(items: Sequence[str]) -> list[tuple[str, Path]]:
    """`label=path`, or a bare path whose label is the name of the folder holding it."""
    out: list[tuple[str, Path]] = []
    for item in items:
        label, sep, rest = item.partition("=")
        if sep and not Path(item).exists():
            out.append((label, Path(rest)))
        else:
            path = Path(item)
            out.append((path.resolve().parent.name, path))
    return out


def load_set_file(path: Path) -> tuple[list[tuple[str, Path]], str | None, bool]:
    try:
        data = tomllib.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, tomllib.TOMLDecodeError) as exc:
        raise CompareError(f"Cannot read the tumour-set file {path.name} ({exc}).") from exc
    tumours = data.get("tumour")
    if not isinstance(tumours, list) or not tumours:
        raise CompareError(f"{path.name} lists no tumours. Add a [[tumour]] entry for each one.")
    specs: list[tuple[str, Path]] = []
    for i, entry in enumerate(tumours, start=1):
        label = entry.get("label") if isinstance(entry, dict) else None
        results = entry.get("results") if isinstance(entry, dict) else None
        if not isinstance(label, str) or not isinstance(results, str):
            raise CompareError(
                f"{path.name}: tumour {i} needs a label and a results path, both as text."
            )
        specs.append((label, (path.parent / results)))
    baseline = data.get("baseline")
    if baseline is not None and not isinstance(baseline, str):
        raise CompareError(f"{path.name}: baseline must be one of the tumour labels.")
    related = data.get("related", False)
    if not isinstance(related, bool):
        raise CompareError(f"{path.name}: related must be true or false.")
    return specs, baseline, related


def _read(label: str, path: Path) -> Tumour:
    try:
        results = read_results(path)
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
    except (OSError, ValueError) as exc:  # pydantic's ValidationError is a ValueError
        raise CompareError(
            f"{label}: cannot read {path} ({exc}). Give the results.json written by `onca analyse`."
        ) from exc
    try:
        bundle = read_bundle(path.parent / "evidence", path)
    except EvidenceError as exc:
        raise CompareError(f"{label}: {exc}") from exc
    return Tumour(label, path.resolve(), results, bundle, digest)


def load_tumour_set(
    specs: Sequence[tuple[str, Path]], baseline: str | None, related: bool
) -> TumourSet:
    if len(specs) < MIN_TUMOURS:
        raise CompareError(f"Give at least two tumours to compare (got {len(specs)}).")
    labels = [label for label, _ in specs]
    for label in labels:
        if not _LABEL.match(label):
            raise CompareError(f"{label!r} cannot be used as a tumour label. {LABEL_RULE}")
    for label in labels:
        if labels.count(label) > 1:
            raise CompareError(
                f"Two tumours are both labelled {label}. Give each a different label with "
                "label=path."
            )
    if baseline is not None and baseline not in labels:
        raise CompareError(
            f"The baseline {baseline!r} is not one of the tumours: {', '.join(labels)}."
        )
    tumours = tuple(_read(label, path) for label, path in specs)
    first = tumours[0]
    for t in tumours[1:]:
        if t.results.build is not first.results.build:
            raise CompareError(
                f"{first.label} is on {to_ucsc(first.results.build)} and {t.label} is on "
                f"{to_ucsc(t.results.build)}. Onca does not convert coordinates between "
                "builds; analyse both tumours on the same build."
            )
    return TumourSet(tumours, baseline, related)
