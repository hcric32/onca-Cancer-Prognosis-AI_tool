import json
from pathlib import Path

from onca.validation_status import _load
from scripts.validation.record_independent_reference import record

FGA = "ploidy.fraction_genome_altered"


def _outcome(
    id_: str,
    output: str,
    status: str,
    *,
    counts: bool = True,
    statistic: str = "rho=0.910",
    n: int = 9000,
    n_matched: int = 9000,
    reason: str | None = None,
    agree: str | None = None,
    disagree: str | None = None,
    coverage: float | None = None,
    bands: dict[str, str] | None = None,
) -> dict:
    return {
        "id": id_,
        "output": output,
        "statement": f"statement {id_}",
        "status": status,
        "statistic": statistic,
        "expected": "rho >= 0.80",
        "n": n,
        "n_matched": n_matched,
        "coverage": coverage,
        "agree": agree,
        "disagree": disagree,
        "purity_bands": bands or {},
        "median_abs_diff": 0.031,
        "reason": reason,
        "counts_toward_status": counts,
        "run_date": "2026-11-10",
        "onca_version": "0.1.0",
    }


def _kb(id_: str, output: str, status: str) -> dict:
    return {
        "id": id_,
        "output": output,
        "statement": f"kb {id_}",
        "gene": None,
        "arm": None,
        "cancer_type": None,
        "status": status,
        "observed": "33 types",
        "expected": "Spearman rho >= 0.70",
        "statistic": "Spearman rho=0.97",
        "n": 9966,
        "reason": None,
        "run_date": "2026-11-05",
        "onca_version": "0.1.0",
    }


def _caller(id_: str, status: str, **extra: object) -> dict:
    return {
        "id": id_,
        "kind": "caller",
        "statement": f"caller {id_}",
        "status": status,
        "statistic": "r=0.885",
        "expected": "r >= 0.90",
        "n": 9966,
        "run_date": "2026-09-25",
        "source": "concordance-thresholds.md",
        **extra,
    }


def _status() -> dict:
    return {
        FGA: {
            "validated": False,
            "evidence": "no pre-registered check covers this feature",
            "date": "2026-10-01",
            "known_biology": [_kb("fga_by_type", FGA, "passed")],
        },
        "wgii": {
            "validated": False,
            "evidence": "wGII vs ASCAT GI FAIL",
            "date": "2026-09-25",
            "known_biology": [_kb("wgii_by_type", "wgii", "passed")],
            "checks": [
                _caller(
                    "wgii_vs_ascat_gi",
                    "failed",
                    superseded_by="wgii_burrell_absolute",
                    superseded_reason="wrong yardstick",
                )
            ],
        },
        "ploidy": {
            "validated": True,
            "evidence": "kept by owner decision",
            "date": "2026-10-01",
            "checks": [
                _caller("ploidy_vs_absolute", "failed", owner_exception="Owner decision 2026-10-01")
            ],
        },
        "loh": {"validated": True, "evidence": "PASS", "date": "2026-09-25"},
    }


def _setup(
    tmp_path: Path, outcomes: list[dict], status: dict | None = None, disagreements: int = 3
) -> tuple[Path, Path, Path]:
    status_path = tmp_path / "validation_status.json"
    status_path.write_text(json.dumps(status or _status()))
    results = tmp_path / "independent_reference_results.json"
    results.write_text(json.dumps(outcomes))
    tsv = tmp_path / "doubling_disagreement.tsv"
    rows = [f"TCGA-00-000{i}\tOV\tTrue\tFalse" for i in range(disagreements)]
    tsv.write_text("\n".join(["patient\tcancer_type\tonca_wgd\tabsolute_wgd", *rows]) + "\n")
    doc = tmp_path / "checks.md"
    doc.write_text("# Checks\n\n## Results log\n\n*(Empty until the first run.)*\n")
    return status_path, results, doc


def _run(tmp_path: Path, outcomes: list[dict], status: dict | None = None) -> tuple[dict, str]:
    status_path, results, doc = _setup(tmp_path, outcomes, status)
    record(results, status_path, doc, run_label="2026-11-10")
    _load(status_path)  # the strict rule still loads
    return json.loads(status_path.read_text()), doc.read_text()


def test_all_counting_pass_sets_validated(tmp_path: Path) -> None:
    out, _ = _run(
        tmp_path,
        [_outcome("fga_thorsson", FGA, "passed"), _outcome("fga_cbioportal", FGA, "passed")],
    )
    entry = out[FGA]
    assert entry["validated"] is True
    assert [c["id"] for c in entry["checks"]] == ["fga_thorsson", "fga_cbioportal"]
    check = entry["checks"][0]
    assert check["kind"] == "independent_reference"
    assert check["counts_toward_status"] is True
    assert check["status"] == "passed"
    assert check["n"] == 9000
    assert "rho=0.910" in check["statistic"]
    assert "median |diff|=0.031" in check["statistic"]
    assert "fga_thorsson passed" in entry["evidence"]
    assert entry["date"] == "2026-11-10"
    # untouched keys are left alone
    assert out["loh"] == _status()["loh"]


def test_one_counting_fail_unvalidates(tmp_path: Path) -> None:
    out, _ = _run(
        tmp_path,
        [
            _outcome("fga_thorsson", FGA, "passed"),
            _outcome("fga_cbioportal", FGA, "failed", statistic="rho=0.700"),
        ],
    )
    entry = out[FGA]
    assert entry["validated"] is False
    assert "fga_cbioportal failed (rho=0.700" in entry["evidence"]


def test_not_checked_counting_leaves_unvalidated(tmp_path: Path) -> None:
    out, _ = _run(
        tmp_path,
        [
            _outcome("fga_thorsson", FGA, "passed"),
            _outcome(
                "fga_cbioportal", FGA, "not checked", statistic="n/a", n=50, reason="50 < 100"
            ),
        ],
    )
    entry = out[FGA]
    assert entry["validated"] is False
    assert "fga_cbioportal not checked" in entry["evidence"]
    assert "50 < 100" in entry["checks"][1]["statistic"]


def test_non_counting_fail_does_not_block(tmp_path: Path) -> None:
    out, _ = _run(
        tmp_path,
        [
            _outcome("wgii_burrell_absolute", "wgii", "passed", statistic="r=0.950"),
            _outcome(
                "wgii_burrell_absolute_rescaled",
                "wgii",
                "failed",
                counts=False,
                statistic="r=0.400",
            ),
        ],
    )
    entry = out["wgii"]
    assert entry["validated"] is True
    rescaled = next(c for c in entry["checks"] if c["id"] == "wgii_burrell_absolute_rescaled")
    assert rescaled["counts_toward_status"] is False


def test_superseded_gi_ignored_for_wgii(tmp_path: Path) -> None:
    out, _ = _run(
        tmp_path, [_outcome("wgii_burrell_absolute", "wgii", "passed", statistic="r=0.950")]
    )
    entry = out["wgii"]
    assert entry["validated"] is True
    assert [c["id"] for c in entry["checks"]] == ["wgii_vs_ascat_gi", "wgii_burrell_absolute"]
    assert entry["evidence"].startswith("wGII vs ASCAT GI FAIL; ")


def test_failed_known_biology_blocks(tmp_path: Path) -> None:
    status = _status()
    status["wgii"]["known_biology"] = [_kb("wgii_by_type", "wgii", "failed")]
    out, _ = _run(
        tmp_path,
        [_outcome("wgii_burrell_absolute", "wgii", "passed", statistic="r=0.950")],
        status,
    )
    assert out["wgii"]["validated"] is False


def test_owner_exception_respected(tmp_path: Path) -> None:
    out, _ = _run(tmp_path, [_outcome("ploidy_extra", "ploidy", "passed")])
    assert out["ploidy"]["validated"] is True


def test_rerun_replaces_same_id(tmp_path: Path) -> None:
    status = _status()
    status_path, results, doc = _setup(
        tmp_path, [_outcome("fga_thorsson", FGA, "failed", statistic="rho=0.500")], status
    )
    record(results, status_path, doc, run_label="2026-11-10")
    results.write_text(json.dumps([_outcome("fga_thorsson", FGA, "passed")]))
    record(results, status_path, doc, run_label="2026-11-11")
    entry = json.loads(status_path.read_text())[FGA]
    assert [c["status"] for c in entry["checks"]] == ["passed"]
    assert entry["validated"] is True


def test_unknown_output_key_is_an_error(tmp_path: Path) -> None:
    status_path, results, doc = _setup(tmp_path, [_outcome("x", "nope", "passed")])
    try:
        record(results, status_path, doc, run_label="2026-11-10")
    except ValueError as e:
        assert "nope" in str(e)
    else:
        raise AssertionError("expected ValueError")


def test_log_entry_lists_disagreement_count(tmp_path: Path) -> None:
    _, text = _run(
        tmp_path,
        [
            _outcome(
                "fga_thorsson",
                FGA,
                "passed",
                bands={"<=0.4": "rho=0.700 (n=500)", ">0.8": "rho=0.950 (n=900)"},
            ),
            _outcome(
                "wgii_burrell_absolute",
                "wgii",
                "passed",
                statistic="r=0.950",
                n=7000,
                n_matched=8500,
                coverage=0.824,
                agree="r=0.950 (n=7000)",
                disagree="r=0.600 (n=1500)",
            ),
        ],
    )
    assert "*(Empty until the first run.)*" not in text
    assert "### 2026-11-10" in text
    assert "Genome-doubling disagreements: 3 tumours" in text
    assert "doubling_disagreement.tsv" in text
    assert "2 passed, 0 failed, 0 not checked" in text
    assert "| `wgii_burrell_absolute` | passed | r=0.950 | rho >= 0.80 | 8500 | 7000 |" in text
    assert "r=0.950 (n=7000)" in text and "r=0.600 (n=1500)" in text
    assert "0.824" in text
    assert "<=0.4: rho=0.700 (n=500); >0.8: rho=0.950 (n=900)" in text


def test_log_entry_lists_matching_counts_when_present(tmp_path: Path) -> None:
    status_path, results, doc = _setup(tmp_path, [_outcome("fga_thorsson", FGA, "passed")])
    counts = {"thorsson": {"rows read": 11080, "matched to Onca": 9142}}
    (tmp_path / "independent_reference_matching.json").write_text(json.dumps(counts))
    record(results, status_path, doc, run_label="2026-11-10")
    text = doc.read_text()
    assert "- thorsson: rows read 11080; matched to Onca 9142" in text


# --- final-review fixes: when a key may become validated, approval commits ---

CX = "cin_signatures.CX3"
CX_EVIDENCE = (
    "reference distribution built from whole-number ASCAT copy number, outside the method's "
    "validated input"
)


def test_reported_only_checks_alone_leave_key_unvalidated(tmp_path: Path) -> None:
    out, _ = _run(tmp_path, [_outcome("fga_thorsson", FGA, "passed", counts=False)])
    assert out[FGA]["validated"] is False


def test_evidence_only_false_is_never_flipped(tmp_path: Path, capsys) -> None:
    # A key not validated for a reason held only in its evidence text stays not validated,
    # even with a passing counting check; the script says so.
    status = _status()
    status[CX] = {"validated": False, "evidence": CX_EVIDENCE, "date": "2026-10-01"}
    out, _ = _run(tmp_path, [_outcome("cx3_check", CX, "passed")], status)
    assert out[CX]["validated"] is False
    assert f"{CX}: kept not validated" in capsys.readouterr().out


def test_false_with_passing_checks_already_recorded_is_never_flipped(tmp_path: Path) -> None:
    # Its False is not explained by its recorded checks (they would allow True).
    status = _status()
    status["loh"] = {
        "validated": False,
        "evidence": "owner held back",
        "date": "2026-09-25",
        "checks": [_caller("loh_vs_ascat", "passed")],
    }
    out, _ = _run(tmp_path, [_outcome("loh_extra", "loh", "passed")], status)
    assert out["loh"]["validated"] is False


def test_flips_are_printed(tmp_path: Path, capsys) -> None:
    status = _status()
    status["loh"]["checks"] = [_caller("loh_vs_ascat", "passed")]
    _run(
        tmp_path,
        [
            _outcome("fga_thorsson", FGA, "passed"),
            _outcome("loh_extra", "loh", "failed", statistic="r=0.100"),
        ],
        status,
    )
    printed = capsys.readouterr().out
    assert f"{FGA}: validated False -> True" in printed
    assert "loh: validated True -> False" in printed


def test_approval_commit_copied_from_registry(tmp_path: Path) -> None:
    out, _ = _run(tmp_path, [_outcome("fga_thorsson", FGA, "passed")])
    assert out[FGA]["checks"][0]["approval_commit"] == "f8618f9"
    out2, _ = _run(tmp_path, [_outcome("not_registered", FGA, "passed")])
    assert "approval_commit" not in out2[FGA]["checks"][0]


def test_rerun_keeps_the_tag_and_source_name(tmp_path: Path) -> None:
    status = _status()
    status["wgii"]["checks"].append(
        _caller("rerun", "passed", tests="independent", source_name="ABSOLUTE")
    )
    new, _ = _run(tmp_path, [_outcome("rerun", "wgii", "failed")], status)
    check = next(c for c in new["wgii"]["checks"] if c["id"] == "rerun")
    assert (check["status"], check["tests"], check["source_name"]) == (
        "failed",
        "independent",
        "ABSOLUTE",
    )
