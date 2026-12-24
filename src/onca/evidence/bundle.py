"""Write and read the evidence bundle: findings.json, manifest.json and one CSV per table.

The bundle holds raw segments, so it is local data only. It is written atomically and linked to
its results.json by checksum, so a stale or damaged bundle is refused rather than trusted.
"""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any, Literal, cast

from pydantic import TypeAdapter, ValidationError

from onca.atomic import write_directory
from onca.evidence.model import COLUMNS, EvidenceBundle, Finding, Manifest, TableInfo, TableName
from onca.results import AnalysisResults, read_results

ErrorKind = Literal["missing", "mismatch", "damaged", "outdated"]
_REBUILD = "Run `onca evidence build` to rebuild it."
_SNVS_AT_RISK = (
    "the evidence folder holds a per-mutation table (snvs.csv) that cannot be matched to this "
    "results.json, and a rebuild would delete it. Re-run `onca analyse` with the mutations file, "
    "or move snvs.csv out of the evidence folder first."
)
_CHANGED = "its content changed after Onca wrote it"
_FINDINGS = TypeAdapter(list[Finding])


class EvidenceError(Exception):
    def __init__(self, kind: ErrorKind, message: str) -> None:
        super().__init__(message)
        self.kind: ErrorKind = kind


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _cell(value: Any) -> str:
    if hasattr(value, "item") and not isinstance(value, (list, tuple, str, bytes)):
        value = value.item()  # numpy scalar -> python scalar
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        return repr(value)
    if isinstance(value, (list, tuple)):
        return ";".join(str(v) for v in value)
    return str(value)


def _write_tables(tmp_dir: Path, bundle: EvidenceBundle) -> None:
    for name, cols in COLUMNS.items():
        keys = list(cols)
        with (tmp_dir / f"{name}.csv").open("w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh, lineterminator="\n")
            writer.writerow(keys)
            for row in bundle.tables.get(name, []):
                writer.writerow([_cell(row.get(k)) for k in keys])


def _fill(tmp: Path, bundle: EvidenceBundle, results_sha256: str) -> None:
    _write_tables(tmp, bundle)
    findings = [f.model_dump(mode="json") for f in bundle.findings]
    (tmp / "findings.json").write_text(
        json.dumps(findings, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    tables = {
        name: info.model_copy(update={"sha256": _sha256(tmp / f"{name}.csv")})
        for name, info in bundle.manifest.tables.items()
    }
    manifest = bundle.manifest.model_copy(
        update={
            "results_sha256": results_sha256,
            "findings_sha256": _sha256(tmp / "findings.json"),
            "tables": tables,
        }
    )
    (tmp / "manifest.json").write_text(
        json.dumps(manifest.model_dump(mode="json"), indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )


def write_bundle(bundle: EvidenceBundle, out_dir: Path, results_path: Path) -> Path:
    """Write `out_dir/evidence`, replacing any previous bundle atomically; returns its path."""
    return write_directory(
        out_dir / "evidence", lambda tmp: _fill(tmp, bundle, _sha256(results_path))
    )


def _kept_snvs(evidence_dir: Path, results_sha256: str) -> list[dict[str, Any]]:
    """The per-mutation rows of the bundle about to be replaced. A rebuild has no mutations file
    and cannot recreate them, so rows that cannot be tied to this results.json are refused."""
    path = evidence_dir / "snvs.csv"
    if not path.exists():
        return []
    try:
        with path.open(encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh)
            rows: list[dict[str, Any]] = list(reader)
            header = list(reader.fieldnames or [])
        if not rows:
            return []
        manifest = json.loads((evidence_dir / "manifest.json").read_text(encoding="utf-8"))
        belongs = (
            manifest["results_sha256"] == results_sha256
            and manifest["tables"]["snvs"]["rows"] == len(rows)
            and manifest["tables"]["snvs"].get("sha256") in (None, "", _sha256(path))
            and header == list(COLUMNS["snvs"])
            and all(None not in r and None not in r.values() for r in rows)
        )
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as e:
        raise EvidenceError("damaged", _SNVS_AT_RISK) from e
    if not belongs:
        raise EvidenceError("damaged", _SNVS_AT_RISK)
    return rows


def _unchanged_sha256(results_path: Path, results: AnalysisResults) -> str:
    """The checksum of results.json, refused unless the file still holds `results`."""
    digest = _sha256(results_path)
    try:
        same = read_results(results_path).model_dump_json() == results.model_dump_json()
    except ValueError:
        same = False
    if not same or _sha256(results_path) != digest:
        raise EvidenceError(
            "mismatch",
            f"{results_path.name} changed while its evidence was being rebuilt. Try again.",
        )
    return digest


def write_rebuilt_bundle(
    bundle: EvidenceBundle, results_path: Path, results: AnalysisResults
) -> EvidenceBundle:
    """Replace the evidence beside results.json with a bundle rebuilt from `results`, carrying
    the old per-mutation rows over; returns the bundle as written."""
    evidence_dir = results_path.parent / "evidence"
    written = bundle

    def fill(tmp: Path) -> None:  # reads the old rows here, while no other writer can swap them
        nonlocal written
        digest = _unchanged_sha256(results_path, results)
        snvs = _kept_snvs(evidence_dir, digest)
        info = TableInfo(rows=len(snvs), columns=COLUMNS["snvs"])
        manifest = bundle.manifest.model_copy(
            update={"tables": {**bundle.manifest.tables, "snvs": info}}
        )
        written = bundle.model_copy(
            update={"tables": {**bundle.tables, "snvs": snvs}, "manifest": manifest}
        )
        _fill(tmp, written, digest)

    write_directory(evidence_dir, fill)
    return written


def _damaged(name: str, detail: object) -> EvidenceError:
    return EvidenceError(
        "damaged", f"The evidence file {name} is missing or unreadable ({detail}). {_REBUILD}"
    )


def read_bundle(evidence_dir: Path, results_path: Path) -> EvidenceBundle:
    """Load and verify a bundle against its results.json. Table rows stay as strings."""
    if not evidence_dir.is_dir():
        raise EvidenceError(
            "missing",
            f"No evidence found at {evidence_dir}. Run "
            f"`onca evidence build {results_path} --input <segments file>` to create it.",
        )
    name = "manifest.json"
    try:
        raw = json.loads((evidence_dir / name).read_text(encoding="utf-8"))
        if not isinstance(raw, dict) or raw.get("schema_version") != "2":
            raise EvidenceError(
                "outdated", "This evidence was made by an older version of Onca. " + _REBUILD
            )
        manifest = Manifest.model_validate(raw)
        name = "findings.json"
        findings = _FINDINGS.validate_json((evidence_dir / name).read_text(encoding="utf-8"))
        if manifest.findings_sha256 not in ("", _sha256(evidence_dir / name)):
            raise _damaged(name, _CHANGED)
        name = results_path.name
        digest = _sha256(results_path)
    except (OSError, json.JSONDecodeError, ValidationError, csv.Error, UnicodeDecodeError) as e:
        raise _damaged(name, e) from e
    if digest != manifest.results_sha256:
        raise EvidenceError(
            "mismatch",
            f"This evidence belongs to a different analysis than {results_path.name}. {_REBUILD}",
        )
    if unlisted := [t for t in COLUMNS if t not in manifest.tables]:
        raise _damaged("manifest.json", f"it does not list {', '.join(unlisted)}")
    tables: dict[TableName, list[dict[str, Any]]] = {}
    for table, info in manifest.tables.items():
        name = f"{table}.csv"
        try:
            with (evidence_dir / name).open(encoding="utf-8", newline="") as fh:
                reader = csv.DictReader(fh)
                rows = list(reader)
                header = list(reader.fieldnames or [])
            digest = _sha256(evidence_dir / name)
        except (OSError, csv.Error, UnicodeDecodeError) as e:
            raise _damaged(name, e) from e
        if len(rows) != info.rows:
            raise _damaged(name, f"expected {info.rows} rows, found {len(rows)}")
        if info.sha256 not in ("", digest):
            raise _damaged(name, _CHANGED)
        if header != list(COLUMNS.get(cast(TableName, table), header)):
            raise _damaged(name, "its columns are not the expected ones")
        tables[cast(TableName, table)] = [dict(r) for r in rows]
    try:
        return EvidenceBundle(manifest=manifest, findings=findings, tables=tables)
    except ValidationError as e:
        raise _damaged("manifest.json", e) from e
