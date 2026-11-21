"""TCGA patients with two tumour samples, from the Genomic Data Commons (comparison spec §9).

The selection rule is fixed here and its output is committed before any pair is analysed, so
the real-data check cannot be tuned to its results. Files are open access and stay outside
the repository."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Literal

import httpx

GDC_FILES = "https://api.gdc.cancer.gov/files"
GDC_DATA = "https://api.gdc.cancer.gov/data"
WORKFLOW = "ASCAT2"  # the only GDC allele-specific workflow with two tumours per patient
PER_STRATUM = 6
Stratum = Literal["metastasis", "recurrence"]
OTHER_TYPE: dict[str, Stratum] = {"Metastatic": "metastasis", "Recurrent Tumor": "recurrence"}
PRIMARY = "Primary Tumor"
# The committed pair list, found from this file rather than the working directory. It is
# part of the source checkout (tests/), not of an installed package.
COMMITTED_PAIRS = Path(__file__).resolve().parents[3] / "tests" / "compare" / "gdc_pairs.json"
_FIELDS = (
    "file_id,md5sum,cases.submitter_id,cases.project.project_id,"
    "cases.samples.submitter_id,cases.samples.sample_type,cases.samples.tissue_type,access"
)


@dataclass(frozen=True)
class PickedFile:
    sample: str
    sample_type: str
    file_id: str
    md5: str


@dataclass(frozen=True)
class PairPick:
    case: str
    cancer_type: str
    stratum: Stratum
    primary: PickedFile
    other: PickedFile


def select_pairs(hits: Sequence[Mapping[str, Any]]) -> list[PairPick]:
    """Patients with exactly two tumour samples, a primary and a metastasis or recurrence.

    Per stratum: projects in name order, one patient at a time from each in turn (patients in
    identifier order), until PER_STRATUM are chosen. A sample with several files uses the file
    with the lowest file id. Patients with two primaries, an additional new primary, or three
    or more tumour samples are left out."""
    by_case: dict[str, dict[str, PickedFile]] = {}
    project: dict[str, str] = {}
    for h in hits:
        for case in h["cases"]:
            project[case["submitter_id"]] = case["project"]["project_id"]
            for s in case["samples"]:
                if s["tissue_type"] != "Tumor":
                    continue
                picked = PickedFile(s["submitter_id"], s["sample_type"], h["file_id"], h["md5sum"])
                samples = by_case.setdefault(case["submitter_id"], {})
                current = samples.get(picked.sample)
                if current is None or picked.file_id < current.file_id:
                    samples[picked.sample] = picked
    queues: dict[Stratum, dict[str, list[PairPick]]] = {"metastasis": {}, "recurrence": {}}
    for case in sorted(by_case):
        files = list(by_case[case].values())
        if len(files) != 2:
            continue
        primary = [f for f in files if f.sample_type == PRIMARY]
        other = [f for f in files if f.sample_type in OTHER_TYPE]
        if len(primary) != 1 or len(other) != 1:
            continue
        stratum = OTHER_TYPE[other[0].sample_type]
        pick = PairPick(case, project[case].removeprefix("TCGA-"), stratum, primary[0], other[0])
        queues[stratum].setdefault(project[case], []).append(pick)
    out: list[PairPick] = []
    for stratum in ("metastasis", "recurrence"):
        by_project = queues[stratum]
        chosen: list[PairPick] = []
        while len(chosen) < PER_STRATUM and any(by_project.values()):
            for name in sorted(by_project):
                if by_project[name] and len(chosen) < PER_STRATUM:
                    chosen.append(by_project[name].pop(0))
        out += chosen
    return out


RECURRENT = "Recurrent Tumor"


def select_recurrence_pairs(
    hits: Sequence[Mapping[str, Any]], assume_open: bool = False
) -> list[PairPick]:
    """Every case with a primary tumour and a recurrent tumour allele-specific segment file.

    Unlike select_pairs there is no cap and no balancing: the relapse check (evolution spec
    4.6, check 3) wants all usable pairs. Only open-access files count: a hit whose ``access``
    is not "open" is ignored, and a hit with no ``access`` field counts as open only when
    ``assume_open`` is set (the caller listed with ``fetch_listing(open_only=True)``).
    Extra tumour samples of the case (a second recurrence,
    a metastasis) are ignored; when a case has several primaries or recurrences the one with the
    lowest sample id is used, and a sample with several files uses the lowest file id. Pairs
    are ordered by project, then case."""
    by_case: dict[str, dict[str, PickedFile]] = {}
    project: dict[str, str] = {}
    for h in hits:
        if h.get("access", "open" if assume_open else None) != "open":
            continue
        for case in h["cases"]:
            for s in case["samples"]:
                if s["tissue_type"] != "Tumor" or s["sample_type"] not in (PRIMARY, RECURRENT):
                    continue
                project[case["submitter_id"]] = case["project"]["project_id"]
                picked = PickedFile(s["submitter_id"], s["sample_type"], h["file_id"], h["md5sum"])
                samples = by_case.setdefault(case["submitter_id"], {})
                current = samples.get(picked.sample)
                if current is None or picked.file_id < current.file_id:
                    samples[picked.sample] = picked
    out: list[PairPick] = []
    for case in sorted(by_case, key=lambda c: (project[c], c)):
        files = sorted(by_case[case].values(), key=lambda f: f.sample)
        primary = [f for f in files if f.sample_type == PRIMARY]
        recurrent = [f for f in files if f.sample_type == RECURRENT]
        if primary and recurrent:
            name = project[case].removeprefix("TCGA-")
            out.append(PairPick(case, name, "recurrence", primary[0], recurrent[0]))
    return out


def fetch_listing(
    client: httpx.Client, open_only: bool = False, extra_fields: str = ""
) -> list[dict[str, Any]]:
    filters: dict[str, Any] = {
        "op": "and",
        "content": [
            {"op": "=", "content": {"field": "cases.project.program.name", "value": "TCGA"}},
            {
                "op": "=",
                "content": {
                    "field": "data_type",
                    "value": "Allele-specific Copy Number Segment",
                },
            },
            {"op": "=", "content": {"field": "analysis.workflow_type", "value": WORKFLOW}},
        ],
    }
    if open_only:
        filters["content"].append({"op": "=", "content": {"field": "access", "value": "open"}})
    resp = client.get(
        GDC_FILES,
        params={
            "filters": json.dumps(filters),
            "fields": _FIELDS + ("," + extra_fields if extra_fields else ""),
            "format": "JSON",
            "size": "20000",
        },
        timeout=300,
    )
    resp.raise_for_status()
    hits: list[dict[str, Any]] = resp.json()["data"]["hits"]
    return hits


def picks_json(picks: Sequence[PairPick]) -> str:
    return json.dumps([asdict(p) for p in picks], indent=2) + "\n"


def load_picks(path: Path) -> list[PairPick]:
    return [
        PairPick(
            d["case"],
            d["cancer_type"],
            d["stratum"],
            PickedFile(**d["primary"]),
            PickedFile(**d["other"]),
        )
        for d in json.loads(path.read_text(encoding="utf-8"))
    ]


def _download(f: PickedFile, target: Path, client: httpx.Client) -> None:
    if target.exists() and hashlib.md5(target.read_bytes()).hexdigest() == f.md5:
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    resp = client.get(f"{GDC_DATA}/{f.file_id}", follow_redirects=True, timeout=120)
    resp.raise_for_status()
    actual = hashlib.md5(resp.content).hexdigest()
    if actual != f.md5:
        raise ValueError(
            f"{f.sample}: checksum mismatch (expected {f.md5}, got {actual}). The upstream "
            "file changed; review it before updating the committed pair list."
        )
    partial = target.with_suffix(target.suffix + ".part")
    partial.write_bytes(resp.content)
    partial.replace(target)


def fetch_pairs(picks: Sequence[PairPick], dest: Path, client: httpx.Client | None = None) -> Path:
    own = client is None
    http = client or httpx.Client()
    try:
        for p in picks:
            for f in (p.primary, p.other):
                _download(f, dest / p.case / f"{f.sample}.seg.txt", http)
    except httpx.HTTPError as exc:
        raise ValueError(f"GDC download failed: {exc}") from exc
    finally:
        if own:
            http.close()
    return dest
