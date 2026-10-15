"""Evidence lookups for chat (wider-chat spec §4). Synthetic tumours only."""

import json
import re
from pathlib import Path

import pytest

from onca.agent.grounding import (
    SLOT,
    Claim,
    GroundingContext,
    ground,
    has_model_number,
    panel_symbols,
)
from onca.agent.lookups import EvidenceOut, Lookups, ToolInputError, chromosome_measures
from onca.agent.pseudonyms import Pseudonyms
from onca.evidence.bundle import read_bundle
from onca.evidence.explain import readable_point
from onca.evidence.model import EvidenceBundle, param_text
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


# --- Every number in a lookup result is a value slot (final review I3) --------------------


def _texts(out: EvidenceOut) -> list[str]:
    s = out.sensitivity
    return [
        out.title,
        out.rule,
        out.citation,
        *s.tested,
        *s.changed_at,
        *s.not_applicable,
        s.note or "",
        *out.parameter_overrides.values(),
    ]


def _fill(text: str, lk: Lookups) -> str:
    return SLOT.sub(lambda m: lk.values[m.group(1)].display, text)


def test_rule_and_sensitivity_numbers_are_slots(tmp_path: Path) -> None:
    b = _bundle(tmp_path)
    lk = Lookups(Pseudonyms())
    for f in b.findings:
        out = lk.evidence(b, f.id)
        for text in _texts(out):
            # No number the model could only quote by writing it: each is a slot.
            assert not has_model_number(text), (f.id, text)
            for vid in SLOT.findall(text):
                assert out.values[vid] == lk.values[vid].display
                assert lk.values[vid].descriptive
        # Filled locally, the text is exactly Onca's own text.
        s = out.sensitivity
        assert _fill(out.rule, lk) == f.rule
        assert _fill(out.citation, lk) == f.source.citation
        assert [_fill(x, lk) for x in s.tested] == [readable_point(x) for x in f.sensitivity.tested]
        assert [_fill(x, lk) for x in s.changed_at] == [
            readable_point(x) for x in f.sensitivity.changed_at
        ]


def test_amplification_rule_arithmetic_is_slotted(tmp_path: Path) -> None:
    b = _bundle(tmp_path)
    f = next(f for f in b.findings if f.id == "gene:CCND1")
    assert " x " in f.rule and "=" in f.rule  # "2 x 2.00 = 4.01 copies"
    lk = Lookups(Pseudonyms())
    out = lk.evidence(b, f.id)
    slots = SLOT.findall(out.rule)
    assert len(slots) >= 4 and all(s.startswith("e1:gene:CCND1.rule.") for s in slots)
    assert all(re.search(r"[0-9]", lk.values[s].display) for s in slots)


def test_changed_at_reuses_the_tested_slot(tmp_path: Path) -> None:
    b = _bundle(tmp_path)
    f = next(f for f in b.findings if f.sensitivity.tested)
    point = f.sensitivity.tested[0]
    f = f.model_copy(
        update={"sensitivity": f.sensitivity.model_copy(update={"changed_at": [point]})}
    )
    b = b.model_copy(update={"findings": [f]})
    out = Lookups(Pseudonyms()).evidence(b, f.id)
    assert out.sensitivity.changed_at == [out.sensitivity.tested[0]]
    assert SLOT.search(out.sensitivity.tested[0])


def test_parameter_overrides_are_slots(tmp_path: Path) -> None:
    b = _bundle(tmp_path)
    f = next(f for f in b.findings if f.id == "wgd")
    f = f.model_copy(
        update={"source": f.source.model_copy(update={"params": {"wgd.fraction": 0.6}})}
    )
    b = b.model_copy(update={"findings": [f]})
    lk = Lookups(Pseudonyms())
    out = lk.evidence(b, "wgd")
    assert out.parameter_overrides == {"wgd.fraction": "{e1:wgd.param.wgd.fraction}"}
    assert lk.values["e1:wgd.param.wgd.fraction"].display == param_text("wgd.fraction", 0.6)


def test_a_claim_can_cite_a_sensitivity_nudge(tmp_path: Path) -> None:
    """The depth answer the spec promises: name the nudge with its value, no claim removed."""
    b = _bundle(tmp_path)
    lk = Lookups(Pseudonyms())
    out = lk.evidence(b, "wgd")
    (slot,) = SLOT.findall(out.sensitivity.tested[0])
    ctx = GroundingContext(
        values=lk.values,
        result_refs=frozenset({out.ref}),
        glossary_ids=frozenset(),
        gene_symbols=panel_symbols(),
        ref_status=lk.ref_status,
    )
    text = f"The WGD call held with the genome-fraction cutoff at {{{slot}}}."
    rendered, removed = ground(
        [Claim(section="answer", kind="observation", text=text, citations=[out.ref])], ctx
    )
    assert removed == [] and "{" not in rendered[0].text
