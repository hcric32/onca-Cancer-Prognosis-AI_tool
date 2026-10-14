"""Evidence lookups for chat (wider-chat spec §4). Synthetic tumours only."""

import json
from pathlib import Path

import pytest

from onca.agent.lookups import Lookups, ToolInputError, chromosome_measures
from onca.agent.pseudonyms import Pseudonyms
from onca.evidence.bundle import read_bundle
from onca.evidence.model import EvidenceBundle
from tests.compare.helpers import AMP, analysed


def _bundle(tmp_path: Path) -> EvidenceBundle:
    results = analysed(tmp_path, "CANARY-LOOKUP-1")
    return read_bundle(results.parent / "evidence", results)


def test_wgd_evidence_has_rule_margin_and_sensitivity_as_slots(tmp_path: Path) -> None:
    lk = Lookups(Pseudonyms())
    out = lk.evidence(_bundle(tmp_path), "wgd")
    assert out.ref == "r1" and out.finding == "wgd"
    assert out.rule and out.citation.startswith("Bielski")
    assert {"e1:wgd.value", "e1:wgd.threshold", "e1:wgd.margin"} <= set(out.values)
    assert out.sensitivity.status in ("holds", "changes", "not_checked")
    for vid, shown in out.values.items():
        assert lk.values[vid].display == shown
    assert lk.ref_status["r1"].name == out.title


def test_gene_evidence_includes_min_cn_position_and_arm(tmp_path: Path) -> None:
    lk = Lookups(Pseudonyms())
    out = lk.evidence(_bundle(tmp_path), "gene:CCND1")
    assert out.call == "amplification"
    assert {"e1:gene:CCND1.min_cn", "e1:gene:CCND1.position"} <= set(out.values)
    assert out.arm == "11q"
    assert lk.values["e1:gene:CCND1.position"].descriptive


def test_region_evidence_lists_genes_and_length(tmp_path: Path) -> None:
    b = _bundle(tmp_path)
    region = next(f.id for f in b.findings if f.id.startswith("region:amplification"))
    out = Lookups(Pseudonyms()).evidence(b, region)
    assert "CCND1" in out.genes
    assert any(k.endswith(".length") for k in out.values)


def test_unknown_finding_names_nearest(tmp_path: Path) -> None:
    with pytest.raises(ToolInputError, match="gene:CCND1"):
        Lookups(Pseudonyms()).evidence(_bundle(tmp_path), "gene:CCND")


def test_failed_finding_reason_is_fixed_text(tmp_path: Path) -> None:
    b = _bundle(tmp_path)
    f = b.findings[0].model_copy(
        update={"status": "failed", "reason": "boom at /home/x/CANARY-LOOKUP-1.seg"}
    )
    b = b.model_copy(update={"findings": [f, *b.findings[1:]]})
    out = Lookups(Pseudonyms()).evidence(b, f.id)
    dumped = out.model_dump_json()
    assert "CANARY" not in dumped and "/home" not in dumped
    assert out.reason == "This tool failed; the details are in the local results only."


def test_chromosome_lookup_lists_arms_regions_and_genes(tmp_path: Path) -> None:
    lk = Lookups(Pseudonyms())
    out = lk.chromosome(_bundle(tmp_path), "11")
    assert {a.arm for a in out.arms} == {"11p", "11q"}
    assert any(r.type == "amplification" for r in out.regions)
    assert "CCND1" in {g.symbol for g in out.genes if g.state == "amplification"}
    assert not lk.values["e1:chr11.altered_fraction"].validated


def test_chromosome_measures_on_planted_amplification(tmp_path: Path) -> None:
    m = chromosome_measures(_bundle(tmp_path), AMP[0])
    assert m["breakpoints"] == 2
    assert m["altered_fraction"] == pytest.approx((AMP[2] - AMP[1] + 1) / m["covered_bp"])


def test_unknown_chromosome_refused(tmp_path: Path) -> None:
    with pytest.raises(ToolInputError, match="1-22 or X"):
        Lookups(Pseudonyms()).chromosome(_bundle(tmp_path), "23")


def test_lookup_results_carry_no_segment_rows_or_ids(tmp_path: Path) -> None:
    lk = Lookups(Pseudonyms())
    text = lk.chromosome(_bundle(tmp_path), "9").model_dump_json() + json.dumps(
        lk.evidence(_bundle(tmp_path), "gene:CDKN2A").model_dump(mode="json")
    )
    assert "segment_id" not in text and "seg-" not in text and "CANARY" not in text
