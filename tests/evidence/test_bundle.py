import csv
import json
from pathlib import Path
from typing import Any

import pytest

from onca.evidence import ensure
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import EvidenceError, read_bundle, write_bundle
from onca.evidence.ensure import NeedsInput, ensure_bundle
from onca.evidence.model import COLUMNS
from onca.results import read_results, write_results
from onca.tools.registry import default_tools
from tests.helpers import busy_profile, drop_checksums, make_profile
from tests.test_cin_signatures import FakeBackend


def _written(tmp_path: Path) -> tuple[Path, Path]:
    results, bundle = run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))
    rp = tmp_path / "results.json"
    write_results(results, rp)
    return write_bundle(bundle, tmp_path, rp), rp


def test_round_trip_and_columns(tmp_path: Path) -> None:
    ev, rp = _written(tmp_path)
    b = read_bundle(ev, rp)
    for name, cols in COLUMNS.items():
        with (ev / f"{name}.csv").open(encoding="utf-8", newline="") as fh:
            header = next(csv.reader(fh))
        assert header == list(cols)
        assert b.manifest.tables[name].columns == cols
    assert b.findings and json.loads((ev / "findings.json").read_text())[0]["id"]


def test_full_precision_floats(tmp_path: Path) -> None:
    cn = 2.1234567890123457  # 17 significant digits: any rounding on the way to disk shows
    results, bundle = run_analysis_with_evidence(
        make_profile([("1", 1, 100_000_000, cn, 1.1234567890123457, 1.0)]),
        default_tools(FakeBackend()),
    )
    rp = tmp_path / "results.json"
    write_results(results, rp)
    ev = write_bundle(bundle, tmp_path, rp)
    assert "\r" not in (ev / "segments.csv").read_bytes().decode("utf-8")
    row = read_bundle(ev, rp).tables["segments"][0]
    assert row["total_cn"] == "2.1234567890123457"
    assert row["major_cn"] == "1.1234567890123457"


def test_mismatched_results_refused(tmp_path: Path) -> None:
    ev, rp = _written(tmp_path)
    rp.write_text(rp.read_text() + " ", encoding="utf-8")
    with pytest.raises(EvidenceError) as exc:
        read_bundle(ev, rp)
    assert exc.value.kind == "mismatch" and "onca evidence build" in str(exc.value)


@pytest.mark.parametrize("victim", ["arms.csv", "findings.json", "manifest.json"])
def test_damaged_or_missing_file_is_clean_error(tmp_path: Path, victim: str) -> None:
    ev, rp = _written(tmp_path)
    (ev / victim).unlink()
    with pytest.raises(EvidenceError) as exc:
        read_bundle(ev, rp)
    assert exc.value.kind in {"damaged", "missing"} and victim in str(exc.value)


def test_row_count_mismatch_is_damaged(tmp_path: Path) -> None:
    ev, rp = _written(tmp_path)
    lines = (ev / "genes.csv").read_text(encoding="utf-8").splitlines()
    (ev / "genes.csv").write_text("\n".join(lines[:-1]) + "\n", encoding="utf-8")
    with pytest.raises(EvidenceError, match=r"genes.csv"):
        read_bundle(ev, rp)


def test_no_bundle_is_missing(tmp_path: Path) -> None:
    rp = tmp_path / "results.json"
    rp.write_text("{}", encoding="utf-8")
    with pytest.raises(EvidenceError) as exc:
        read_bundle(tmp_path / "evidence", rp)
    assert exc.value.kind == "missing"


def test_failed_write_leaves_previous_bundle(tmp_path: Path, monkeypatch) -> None:  # type: ignore[no-untyped-def]
    ev, rp = _written(tmp_path)
    before = (ev / "manifest.json").read_text()
    import onca.evidence.bundle as B

    monkeypatch.setattr(B, "_write_tables", lambda *a, **k: (_ for _ in ()).throw(OSError("disk")))
    _, bundle = run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))
    with pytest.raises(OSError):
        write_bundle(bundle, tmp_path, rp)
    assert (ev / "manifest.json").read_text() == before
    assert not list(tmp_path.glob(".evidence.tmp-*"))


def _make_v1(ev: Path) -> None:
    manifest = json.loads((ev / "manifest.json").read_text(encoding="utf-8"))
    manifest["schema_version"] = "1"
    (ev / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")


def test_v1_bundle_is_outdated(tmp_path: Path) -> None:
    ev, rp = _written(tmp_path)
    _make_v1(ev)
    with pytest.raises(EvidenceError) as e:
        read_bundle(ev, rp)
    assert e.value.kind == "outdated" and "older version of Onca" in str(e.value)


def test_manifest_without_schema_version_is_outdated(tmp_path: Path) -> None:
    ev, rp = _written(tmp_path)
    manifest = json.loads((ev / "manifest.json").read_text(encoding="utf-8"))
    del manifest["schema_version"]
    (ev / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    with pytest.raises(EvidenceError) as e:
        read_bundle(ev, rp)
    assert e.value.kind == "outdated"


def test_ensure_bundle_outdated_without_input(tmp_path: Path) -> None:
    ev, rp = _written(tmp_path)
    _make_v1(ev)
    results = read_results(rp)
    with pytest.raises(NeedsInput) as e:
        ensure_bundle(rp, results, None)
    assert "older version of Onca" in str(e.value)


def test_ensure_bundle_rebuilds_outdated_with_input(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    ev, rp = _written(tmp_path)
    _make_v1(ev)
    results = read_results(rp)
    profile = busy_profile()
    monkeypatch.setattr(ensure, "load_matching_profile", lambda *_: (profile, None))
    monkeypatch.setattr(ensure, "default_tools", lambda: default_tools(FakeBackend()))
    bundle = ensure_bundle(rp, results, tmp_path / "input.tsv")
    assert bundle.manifest.schema_version == "2"
    assert read_bundle(ev, rp).manifest.schema_version == "2"


def test_rebuild_refuses_when_results_were_replaced_meanwhile(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    ev, rp = _written(tmp_path)
    _make_v1(ev)
    before = (ev / "manifest.json").read_bytes()
    results = read_results(rp)
    other = results.model_copy(update={"created_at": "2030-01-01T00:00:00+00:00"})
    rebuild = ensure.rebuild_evidence

    def replaced_while_rebuilding(*args: Any) -> Any:
        bundle = rebuild(*args)
        write_results(other, rp)
        return bundle

    monkeypatch.setattr(ensure, "load_matching_profile", lambda *_: (busy_profile(), None))
    monkeypatch.setattr(ensure, "default_tools", lambda: default_tools(FakeBackend()))
    monkeypatch.setattr(ensure, "rebuild_evidence", replaced_while_rebuilding)
    with pytest.raises(EvidenceError, match="changed while") as e:
        ensure_bundle(rp, results, tmp_path / "input.tsv")
    assert e.value.kind == "mismatch"
    assert (ev / "manifest.json").read_bytes() == before


def _manifest(ev: Path) -> dict[str, Any]:
    raw: dict[str, Any] = json.loads((ev / "manifest.json").read_text(encoding="utf-8"))
    return raw


def _refused_as_damaged(ev: Path, rp: Path, name: str) -> None:
    with pytest.raises(EvidenceError, match=name) as e:
        read_bundle(ev, rp)
    assert e.value.kind == "damaged"


@pytest.mark.parametrize("name", ["genes.csv", "findings.json"])
def test_changed_content_is_damaged(tmp_path: Path, name: str) -> None:
    ev, rp = _written(tmp_path)
    text = (ev / name).read_text(encoding="utf-8")
    assert "CCND1" in text
    (ev / name).write_text(text.replace("CCND1", "CCND9"), encoding="utf-8")  # same row count
    _refused_as_damaged(ev, rp, name)


def test_manifest_without_a_table_is_damaged(tmp_path: Path) -> None:
    ev, rp = _written(tmp_path)
    manifest = _manifest(ev)
    del manifest["tables"]["regions"]
    (ev / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    (ev / "regions.csv").unlink()
    _refused_as_damaged(ev, rp, "regions")


def test_bundle_without_recorded_checksums_still_reads(tmp_path: Path) -> None:
    ev, rp = _written(tmp_path)
    drop_checksums(ev)
    assert read_bundle(ev, rp).tables["genes"]


def test_wrong_header_is_damaged_without_checksums(tmp_path: Path) -> None:
    ev, rp = _written(tmp_path)
    drop_checksums(ev)
    text = (ev / "genes.csv").read_text(encoding="utf-8")
    (ev / "genes.csv").write_text(text.replace("symbol,", "name,", 1), encoding="utf-8")
    _refused_as_damaged(ev, rp, "genes.csv")
