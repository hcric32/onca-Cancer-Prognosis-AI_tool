"""The compact per-turn index (wider-chat spec §3)."""

from pathlib import Path

from onca.agent.index import EVIDENCE_REASONS, build_index
from onca.evidence.bundle import read_bundle
from tests.compare.helpers import analysed


def test_index_lists_events_and_counts_quiet_findings(tmp_path: Path) -> None:
    results = analysed(tmp_path, "CANARY-IDX")
    ix = build_index(read_bundle(results.parent / "evidence", results))
    ids = {line.id for line in ix.findings}
    assert {"wgd", "gene:CCND1", "gene:CDKN2A", "ploidy"} <= ids
    assert "gene:TP53" not in ids  # neutral genes are counted, not listed
    assert ix.quiet["gene"] > 100
    assert ix.evidence == "available"
    assert all(line.sensitivity in ("holds", "changes", "not_checked") for line in ix.findings)


def test_index_without_evidence_says_why_in_fixed_text() -> None:
    ix = build_index(None, unavailable="mismatch")
    assert ix.evidence == "unavailable"
    assert ix.evidence_reason == EVIDENCE_REASONS["mismatch"]
    assert ix.findings == []


def test_index_outdated_evidence_has_its_own_reason() -> None:
    ix = build_index(None, unavailable="outdated")
    assert ix.evidence_reason == "The evidence was made by an older version of Onca."
    assert ix.evidence_reason != EVIDENCE_REASONS["missing"]


def test_index_is_closed_and_has_no_paths(tmp_path: Path) -> None:
    results = analysed(tmp_path, "CANARY-IDX2")
    dumped = build_index(read_bundle(results.parent / "evidence", results)).model_dump_json()
    assert "CANARY" not in dumped and str(tmp_path) not in dumped


def test_index_lists_each_ok_finding_under_its_label(tmp_path: Path) -> None:
    results = analysed(tmp_path, "CANARY-IDX3")
    ix = build_index(read_bundle(results.parent / "evidence", results))
    listed = [i for ids in ix.labels.values() for i in ids]
    assert sorted(listed) == sorted(x.id for x in ix.findings if x.status == "ok")
    [words] = [words for words, ids in ix.labels.items() if "wgd" in ids]
    assert words == "calculated correctly: yes; independent evidence: disagrees (ABSOLUTE)"
