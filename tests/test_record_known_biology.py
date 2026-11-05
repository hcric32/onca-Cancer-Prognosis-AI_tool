import json
from pathlib import Path

from scripts.validation.record_known_biology import record


def _outcome(id_: str, output: str, status: str) -> dict:
    return {
        "id": id_,
        "output": output,
        "statement": f"statement {id_}",
        "gene": None,
        "arm": None,
        "cancer_type": "GBM",
        "status": status,
        "observed": "0.500 (5/10)",
        "expected": "0.400 to 0.600",
        "statistic": "rate=0.500",
        "n": 10,
        "reason": None,
        "run_date": "2026-11-05",
        "onca_version": "0.1.0",
    }


def _setup(tmp_path: Path, outcomes: list[dict]) -> tuple[Path, Path, Path]:
    status = tmp_path / "validation_status.json"
    status.write_text(
        json.dumps(
            {
                "ploidy": {"validated": True, "evidence": "M1a PASS", "date": "2026-10-01"},
                "loh": {"validated": False, "evidence": "not run", "date": "2026-10-01"},
                "wgd": {
                    "validated": True,
                    "evidence": "PASS",
                    "date": "2026-10-01",
                    "known_biology": [_outcome("old", "wgd", "passed")],
                },
            }
        )
    )
    results = tmp_path / "results.json"
    results.write_text(json.dumps(outcomes))
    doc = tmp_path / "checks.md"
    doc.write_text("# Checks\n\n## Results log\n(Append dated results here.)\n")
    return status, results, doc


def test_all_passed_keeps_status_and_never_sets_validated(tmp_path: Path) -> None:
    status, results, doc = _setup(
        tmp_path, [_outcome("a", "ploidy", "passed"), _outcome("b", "loh", "passed")]
    )
    record(results, status, doc, git_commit="abc123", run_label="2026-11-05")
    out = json.loads(status.read_text())
    assert out["ploidy"]["validated"] is True
    assert out["loh"]["validated"] is False  # only an owner decision sets True
    assert [o["id"] for o in out["loh"]["known_biology"]] == ["b"]
    assert out["ploidy"]["evidence"] == "M1a PASS"
    # keys without outcomes in this run are replaced with an empty list
    assert out["wgd"]["known_biology"] == []


def test_failure_removes_validated_and_appends_evidence(tmp_path: Path) -> None:
    status, results, doc = _setup(tmp_path, [_outcome("a", "ploidy", "failed")])
    record(results, status, doc, git_commit="abc123", run_label="2026-11-05")
    out = json.loads(status.read_text())
    assert out["ploidy"]["validated"] is False
    assert out["ploidy"]["evidence"].startswith("M1a PASS; known-biology: ")
    assert "statement a (GBM)" in out["ploidy"]["evidence"]


def test_unknown_output_key_is_an_error(tmp_path: Path) -> None:
    status, results, doc = _setup(tmp_path, [_outcome("a", "nope", "passed")])
    try:
        record(results, status, doc, git_commit="abc123", run_label="2026-11-05")
    except ValueError as e:
        assert "nope" in str(e)
    else:
        raise AssertionError("expected ValueError")


def test_results_log_appended(tmp_path: Path) -> None:
    status, results, doc = _setup(
        tmp_path, [_outcome("a", "ploidy", "passed"), _outcome("b", "loh", "failed")]
    )
    record(results, status, doc, git_commit="abc123", run_label="2026-11-05")
    text = doc.read_text()
    assert "### 2026-11-05" in text
    assert "abc123" in text
    assert "| `a` | 0.500 (5/10) | 0.400 to 0.600 | rate=0.500 | 10 | passed |" in text
    assert "1 passed, 1 failed, 0 not checked" in text
    assert "(Append dated results here.)" in text  # placeholder kept above the entries
