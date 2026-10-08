"""Write and read the evidence bundle: findings.json, manifest.json and one CSV per table.

The bundle holds raw segments, so it is local data only. It is written atomically and linked to
its results.json by checksum, so a stale or damaged bundle is refused rather than trusted.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
from pathlib import Path
from typing import Any, Literal, cast

from pydantic import TypeAdapter, ValidationError

from onca.evidence.model import COLUMNS, EvidenceBundle, Finding, Manifest, TableName

ErrorKind = Literal["missing", "mismatch", "damaged"]
_REBUILD = "Run `onca evidence build` to rebuild it."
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


def write_bundle(bundle: EvidenceBundle, out_dir: Path, results_path: Path) -> Path:
    """Write `out_dir/evidence`, replacing any previous bundle atomically; returns its path."""
    final = out_dir / "evidence"
    tmp = out_dir / f".evidence.tmp-{os.getpid()}"
    old = out_dir / f".evidence.old-{os.getpid()}"
    try:
        if tmp.exists():
            shutil.rmtree(tmp)
        tmp.mkdir(parents=True)
        _write_tables(tmp, bundle)
        findings = [f.model_dump(mode="json") for f in bundle.findings]
        (tmp / "findings.json").write_text(
            json.dumps(findings, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
        )
        manifest = bundle.manifest.model_copy(update={"results_sha256": _sha256(results_path)})
        (tmp / "manifest.json").write_text(
            json.dumps(manifest.model_dump(mode="json"), indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8",
        )
        if final.exists():
            os.replace(final, old)
        try:
            os.replace(tmp, final)
        except BaseException:
            if old.exists() and not final.exists():
                os.replace(old, final)
            raise
        if old.exists():
            shutil.rmtree(old, ignore_errors=True)
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    return final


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
        manifest = Manifest.model_validate_json((evidence_dir / name).read_text(encoding="utf-8"))
        name = "findings.json"
        findings = _FINDINGS.validate_json((evidence_dir / name).read_text(encoding="utf-8"))
        name = results_path.name
        digest = _sha256(results_path)
    except (OSError, json.JSONDecodeError, ValidationError, csv.Error, UnicodeDecodeError) as e:
        raise _damaged(name, e) from e
    if digest != manifest.results_sha256:
        raise EvidenceError(
            "mismatch",
            f"This evidence belongs to a different analysis than {results_path.name}. {_REBUILD}",
        )
    tables: dict[TableName, list[dict[str, Any]]] = {}
    for table, info in manifest.tables.items():
        name = f"{table}.csv"
        try:
            with (evidence_dir / name).open(encoding="utf-8", newline="") as fh:
                rows = list(csv.DictReader(fh))
        except (OSError, csv.Error, UnicodeDecodeError) as e:
            raise _damaged(name, e) from e
        if len(rows) != info.rows:
            raise _damaged(name, f"expected {info.rows} rows, found {len(rows)}")
        tables[cast(TableName, table)] = [dict(r) for r in rows]
    try:
        return EvidenceBundle(manifest=manifest, findings=findings, tables=tables)
    except ValidationError as e:
        raise _damaged("manifest.json", e) from e
