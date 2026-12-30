"""Gene copy-number validation by call type (spec §5.2): amplification calls are validated,
deep-deletion and gain/loss calls are not, regions stay not validated, and results made before
the split (no BY_CALL_FLAG) read exactly as before."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from onca import validation_status as vs
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.report import deterministic_caveats
from onca.agent.summaries import build_summary
from onca.annotation import gene_panel
from onca.evidence.build import finalise_findings, run_analysis_with_evidence
from onca.evidence.model import EvidenceBundle, Finding
from onca.evolution.display import RESEARCH_LINE, evolution_line
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.results import AnalysisResults
from onca.subclonal_display import NO_MUTATIONS
from onca.tools.base import INPUT_OUTSIDE_VALIDATION
from onca.tools.registry import default_tools
from onca.type_panel_display import NO_TYPE_GIVEN
from tests.agent.support import weak_ids
from tests.helpers import (
    NOT_VALIDATED_BEFORE_2026_11_10,
    SegmentSpec,
    check_outcome,
    make_profile,
    patch_known_biology,
    patch_unvalidated,
)
from tests.test_cin_signatures import FakeBackend

PAD = 50_000
# gene -> total copy number over it: amplification, deep deletion, gain
EVENTS = {"ERBB2": 10.0, "CDKN2A": 0.0, "MYC": 3.0}


def _gene(sym: str):  # type: ignore[no-untyped-def]
    return next(g for g in gene_panel(GenomeBuild.GRCH38) if g.gene == sym)


def _specs() -> list[SegmentSpec]:
    events = {_gene(s).chromosome.removeprefix("chr"): (_gene(s), cn) for s, cn in EVENTS.items()}
    specs: list[SegmentSpec] = []
    for c in (*AUTOSOMES, "X"):
        n = chromosome_length(GenomeBuild.GRCH38, c)
        if c in events:
            g, cn = events[c]
            lo, hi = g.start - PAD, g.end + PAD
            specs += [
                (c, 1, lo - 1, 2.0, 1.0, 1.0),
                (c, lo, hi, cn, cn - min(cn, 1.0), min(cn, 1.0)),
                (c, hi + 1, n, 2.0, 1.0, 1.0),
            ]
        else:
            specs.append((c, 1, n, 2.0, 1.0, 1.0))
    return specs


def _run(params=None) -> tuple[AnalysisResults, EvidenceBundle]:  # type: ignore[no-untyped-def]
    return run_analysis_with_evidence(
        make_profile(_specs()),
        default_tools(FakeBackend()),
        created_at="2026-11-06T00:00:00+00:00",
        params=params,
        sensitivity=False,
    )


def _finding(bundle: EvidenceBundle, fid: str) -> Finding:
    return next(f for f in bundle.findings if f.id == fid)


def _region_with(bundle: EvidenceBundle, gene: str) -> Finding:
    rid = next(
        r["region_id"]
        for r in bundle.tables["regions"]
        if gene in (r["genes"].split(";") if isinstance(r["genes"], str) else r["genes"])
    )
    return _finding(bundle, f"region:{rid}")


def test_profile_has_the_three_calls() -> None:
    _, bundle = _run()
    assert _finding(bundle, "gene:ERBB2").call == "amplification"
    assert _finding(bundle, "gene:CDKN2A").call == "deep_deletion"
    assert _finding(bundle, "gene:MYC").call == "gain"


def test_amplification_finding_validated() -> None:
    results, bundle = _run()
    assert vs.BY_CALL_FLAG in results.tool_results["gene_cn"].qc_flags
    assert _finding(bundle, "gene:ERBB2").validation.validated is True


def test_deep_deletion_finding_not_validated() -> None:
    _, bundle = _run()
    assert _finding(bundle, "gene:CDKN2A").validation.validated is False


def test_gain_finding_not_validated() -> None:
    _, bundle = _run()
    assert _finding(bundle, "gene:MYC").validation.validated is False


def test_region_finding_not_validated() -> None:
    _, bundle = _run()
    region = _region_with(bundle, "ERBB2")
    assert region.call == "amplification"
    assert region.validation.validated is False


def test_custom_params_amplification_not_validated() -> None:
    results, bundle = _run(params={"gene_cn": {"region.max_gap": 250_000}})
    r = results.tool_results["gene_cn"]
    assert vs.BY_CALL_FLAG not in r.qc_flags
    assert _finding(bundle, "gene:ERBB2").call == "amplification"
    assert _finding(bundle, "gene:ERBB2").validation.validated is False
    _, values = build_summary(results, Pseudonyms())
    assert values["gene_cn.genes.ERBB2.state"].validated is False


def test_input_outside_validation_amplification_not_validated() -> None:
    results, bundle = _run()
    r = results.tool_results["gene_cn"]
    flagged = r.model_copy(update={"qc_flags": [*r.qc_flags, INPUT_OUTSIDE_VALIDATION]})
    results = results.model_copy(
        update={"tool_results": {**results.tool_results, "gene_cn": flagged}}
    )
    refilled = finalise_findings(results, [_finding(bundle, "gene:ERBB2")])
    assert refilled[0].validation.validated is False
    _, values = build_summary(results, Pseudonyms())
    assert values["gene_cn.genes.ERBB2.state"].validated is False


def test_gene_values_validated_by_call() -> None:
    results, _ = _run()
    _, values = build_summary(results, Pseudonyms())
    assert values["gene_cn.genes.ERBB2.state"].validated is True
    assert values["gene_cn.genes.ERBB2.copy_number"].validated is True
    assert values["gene_cn.genes.CDKN2A.state"].validated is False
    assert values["gene_cn.genes.MYC.state"].validated is False
    # The tool as a whole stays mixed: its other values are not validated.
    assert values["gene_cn.amplified"].validated is False


# Report caveats, summary and value validation for this profile from the pre-split code
# (commit c57f782), captured by running that commit's run_analysis_with_evidence,
# deterministic_caveats and build_summary on the same profile.
PRE_SPLIT = Path(__file__).parent / "gene_cn_pre_split_output.json"


def _strip_flag(results: AnalysisResults) -> AnalysisResults:
    """A fresh result as the pre-split code wrote it: no BY_CALL_FLAG, the not-validated note."""
    r = results.tool_results["gene_cn"]
    old = r.model_copy(
        update={
            "qc_flags": [f for f in r.qc_flags if f != vs.BY_CALL_FLAG],
            "summary": (r.summary or "").replace(vs.gene_cn_call_note(), vs.NOT_VALIDATED_NOTE),
        }
    )
    return results.model_copy(update={"tool_results": {**results.tool_results, "gene_cn": old}})


def test_old_results_without_flag_unchanged(monkeypatch: pytest.MonkeyPatch) -> None:
    # The capture predates the 2026-11-10 independent-reference results; hold those keys at
    # their status then, so this test still checks only the gene_cn split.
    # wGII's doubling caveat (owner decision 2026-11-10) also postdates it.
    patch_unvalidated(monkeypatch, *NOT_VALIDATED_BEFORE_2026_11_10)
    status = vs.load_validation_status()
    status["wgii"] = status["wgii"].model_copy(update={"caveat": None})
    # The four `_r` region known-biology copies (recorded 2026-11-11) postdate it too.
    for key in ("gene_cn.regions.amplification", "gene_cn.regions.deep_deletion"):
        status[key] = status[key].model_copy(update={"known_biology": []})
    expected = json.loads(PRE_SPLIT.read_text(encoding="utf-8"))
    # The capture also predates the input-quality verdict (2026-11-12).
    results = _strip_flag(_run()[0]).model_copy(update={"qc": None})
    # And the two labels (2026-12-27), so its results carry none.
    tools = {k: r.model_copy(update={"labels": None}) for k, r in results.tool_results.items()}
    results = results.model_copy(update={"tool_results": tools})
    # It also predates the evolution-path stage (2026-11-20): drop that stage's two caveat lines
    # and its summary entry; everything else must be unchanged.
    assert results.evolution is not None
    evolution_lines = {evolution_line(results.evolution), RESEARCH_LINE}
    caveats = [c for c in deterministic_caveats(results) if c not in evolution_lines]
    assert caveats == expected["caveats"]
    summary, values = build_summary(results, Pseudonyms())
    dumped = summary.model_dump(mode="json")
    assert dumped.pop("evolution") == [evolution_line(results.evolution)]
    # The capture says "homozygous deletion(s)"; since 2026-12-24 the LOH summary says segments.
    loh = next(t for t in dumped["tools"] if t["tool"] == "loh")
    assert "1 homozygously deleted segment(s) totalling 0.1 Mb" in loh["summary"]
    loh["summary"] = loh["summary"].replace(
        "homozygously deleted segment(s)", "homozygous deletion(s)"
    )
    # The capture also predates the summary's `quality` lines; only that entry is added.
    assert dumped.pop("quality") == ["Input quality: quality checks not run"]
    # It also predates the TCGA type comparison (2026-12-09); no cancer type is given here.
    assert dumped.pop("type_panel") == [NO_TYPE_GIVEN]
    # And the comparison with non-doubled TCGA tumours (2026-12-31).
    assert len(dumped.pop("how_common")) == 1
    # And the subclonal evidence (2026-12-09); no mutation file is given here.
    assert dumped.pop("subclonal") == [NO_MUTATIONS]
    # And the two-hit check (2026-12-25): its text, and its values, which all start "twohit:".
    assert any("add an annotated MAF" in line for line in dumped.pop("two_hit"))
    added = {k for k in dumped["values"] if k.startswith("twohit:")}
    assert "twohit:count:two_hits" in added
    dumped["values"] = {k: v for k, v in dumped["values"].items() if k not in added}
    # `weak` replaced `not_validated` (2026-12-30): the same values count as not tested. It leaves
    # out descriptive values and adds the results' own references.
    refs = {t["ref"] for t in dumped["tools"]}
    weak = dumped.pop("weak")
    assert set(weak) == {"not tested"}
    old = {i for i in weak_ids(weak["not tested"], values) if i not in refs | added}
    before = expected["summary"].pop("not_validated")
    assert old == {k for k in before if not values[k].descriptive}
    # What a tool says of its own validation is no longer sent (2026-12-30): `weak` lists it.
    note = " This method has not yet passed its pre-registered validation"
    for t in expected["summary"]["tools"]:
        t["summary"] = t["summary"] and t["summary"].partition(note)[0]
        t["qc_flags"] = [x for x in t["qc_flags"] if x != "method_not_validated"]
    assert dumped == expected["summary"]
    validated = {k: v.validated for k, v in values.items() if k not in added}
    assert validated == expected["validated"]


def test_new_results_keep_per_call_known_biology_lines() -> None:
    results, _ = _run()
    title = results.tool_results["gene_cn"].title
    caveats = deterministic_caveats(results)
    assert f"{title}: amplification: Known-biology checks: 6 of 6 passed" in caveats
    assert f"{title}: deep deletion: Known-biology checks: 2 of 2 passed" in caveats


def test_report_prints_call_note_for_new_results() -> None:
    results, _ = _run()
    title = results.tool_results["gene_cn"].title
    caveats = deterministic_caveats(results)
    assert f"{title}:{vs.gene_cn_call_note()}" in caveats
    assert f"{title}:{vs.NOT_VALIDATED_NOTE}" not in caveats


def test_gene_cn_summary_carries_call_note() -> None:
    results, _ = _run()
    r = results.tool_results["gene_cn"]
    assert "Amplification calls passed their check" in (r.summary or "")
    assert (r.summary or "").endswith(vs.gene_cn_call_note())
    assert vs.NOT_VALIDATED_NOTE not in (r.summary or "")
    assert "method_not_validated" in r.qc_flags  # the tool as a whole is mixed
    summary, _ = build_summary(results, Pseudonyms())
    tool = next(t for t in summary.tools if t.tool == "gene_cn")
    # The user's summary keeps the note; the model is not sent it (2026-12-30).
    assert "ERBB2 is amplified" in (tool.summary or "")
    assert "passed their check" not in (tool.summary or "")


def test_call_note_wording() -> None:
    note = vs.gene_cn_call_note()
    assert note.startswith(" Amplification calls passed their check")
    assert "kappa 0.529" in note
    assert (
        "Deep-deletion calls failed their check against GISTIC. No check covers gain/loss calls"
        in note
    )
    assert "(see docs/validation/concordance-thresholds.md)." in note
    assert note.endswith("gene calls against GISTIC.")


def test_status_gene_keys() -> None:
    s = vs.load_validation_status()
    assert s["gene_cn.amplification"].validated
    assert not s["gene_cn.deep_deletion"].validated and not s["gene_cn"].validated
    assert not s["gene_cn.gain_loss"].validated
    assert "passed narrowly (kappa 0.529, bar 0.50)" in s["gene_cn.amplification"].evidence
    assert s["gene_cn.gain_loss"].evidence == (
        "no pre-registered check covers gain/loss/neutral gene calls"
    )
    assert s["gene_cn"].evidence == (
        "validated by call type; see gene_cn.amplification, gene_cn.deep_deletion, "
        "gene_cn.gain_loss"
    )
    assert [c.id for c in s["gene_cn.amplification"].checks] == ["gistic_amplification"]
    assert [c.id for c in s["gene_cn.deep_deletion"].checks] == ["gistic_deep_deletion"]
    assert s["gene_cn"].checks == [] and s["gene_cn"].known_biology == []
    amp_ids = {o.id for o in s["gene_cn.amplification"].known_biology}
    assert amp_ids == {
        "gbm_egfr_amplification",
        "ov_ccne1_amp_enriched",
        "brca_erbb2_amp_enriched",
        "region_egfr_amp_gbm",
        "region_erbb2_amp_brca",
        "region_ccne1_amp_ov",
    }
    assert {o.id for o in s["gene_cn.deep_deletion"].known_biology} == {
        "gbm_cdkn2a_deep_deletion",
        "region_cdkn2a_del_gbm",
    }
    assert all(o.output == k for k, e in s.items() for o in e.known_biology)


def test_registry_refiled_by_call_type() -> None:
    from onca.known_biology import load_checks

    out = {c.id: c.output for c in load_checks()}
    for cid in (
        "gbm_egfr_amplification",
        "ov_ccne1_amp_enriched",
        "brca_erbb2_amp_enriched",
        "region_egfr_amp_gbm",
        "region_erbb2_amp_brca",
        "region_ccne1_amp_ov",
    ):
        assert out[cid] == "gene_cn.amplification"
    assert out["gbm_cdkn2a_deep_deletion"] == "gene_cn.deep_deletion"
    assert out["region_cdkn2a_del_gbm"] == "gene_cn.deep_deletion"
    assert "gene_cn" not in out.values()


def test_gene_call_validated() -> None:
    assert vs.gene_call_validated("amplification")
    for call in ("deep_deletion", "gain", "loss", "neutral", "not_covered", "not_assessed", "x"):
        assert not vs.gene_call_validated(call)


def test_failed_deep_deletion_check_leaves_amplification_validated(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    patch_known_biology(
        monkeypatch,
        {
            "gene_cn.deep_deletion": [
                check_outcome(
                    output="gene_cn.deep_deletion",
                    statement="CDKN2A deep deletion test",
                    gene="CDKN2A",
                    status="failed",
                )
            ]
        },
    )
    results, bundle = _run()
    r = results.tool_results["gene_cn"]
    assert vs.BY_CALL_FLAG in r.qc_flags
    assert (r.summary or "").endswith(vs.FAILED_CHECK_NOTE)  # the failure is still shown
    assert _finding(bundle, "gene:ERBB2").validation.validated is True
    cdkn2a = _finding(bundle, "gene:CDKN2A")
    assert cdkn2a.validation.failed_checks == ["CDKN2A deep deletion test"]
    assert cdkn2a.validation.validated is False
    _, values = build_summary(results, Pseudonyms())
    assert values["gene_cn.genes.ERBB2.state"].validated is True
    assert values["gene_cn.genes.CDKN2A.state"].validated is False


def test_input_outside_validation_gets_the_outside_note() -> None:
    from onca.evidence.build import _label

    results, _ = _run()
    tool = next(t for t in default_tools(FakeBackend()) if t.name == "gene_cn")
    base = results.tool_results["gene_cn"].model_copy(
        update={"summary": "Base.", "qc_flags": [INPUT_OUTSIDE_VALIDATION]}
    )
    out = _label(tool, base, {})
    assert out.summary == "Base." + vs.OUTSIDE_VALIDATED_INPUT_NOTE
    assert "Amplification calls passed their check" not in (out.summary or "")
    results = results.model_copy(update={"tool_results": {**results.tool_results, "gene_cn": out}})
    caveats = deterministic_caveats(results)
    assert f"{out.title}:{vs.OUTSIDE_VALIDATED_INPUT_NOTE}" in caveats
    assert not any("Amplification calls passed their check" in c for c in caveats)


def test_failed_amplification_check_stays_on_amplification_calls(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # A failed amplification check on CDKN2A is not shown on CDKN2A's deep-deletion call.
    patch_known_biology(
        monkeypatch,
        {
            "gene_cn.amplification": [
                check_outcome(
                    output="gene_cn.amplification",
                    statement="CDKN2A amplification test",
                    gene="CDKN2A",
                    status="failed",
                ),
                check_outcome(
                    output="gene_cn.amplification",
                    statement="ERBB2 amplification test",
                    gene="ERBB2",
                    status="failed",
                ),
            ]
        },
    )
    results, bundle = _run()
    assert _finding(bundle, "gene:CDKN2A").validation.failed_checks == []
    erbb2 = _finding(bundle, "gene:ERBB2")
    assert erbb2.validation.failed_checks == ["ERBB2 amplification test"]
    assert erbb2.validation.validated is False
    assert _region_with(bundle, "ERBB2").validation.failed_checks == ["ERBB2 amplification test"]
    # A failure on a call key is applied per call; the result is still labelled by call type.
    assert vs.BY_CALL_FLAG in results.tool_results["gene_cn"].qc_flags


def test_failed_check_on_tool_key_blocks_gene_findings(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_known_biology(
        monkeypatch,
        {"gene_cn": [check_outcome(statement="Amplified genes per tumour", status="failed")]},
    )
    results, bundle = _run()
    assert vs.BY_CALL_FLAG not in results.tool_results["gene_cn"].qc_flags
    erbb2 = _finding(bundle, "gene:ERBB2")
    assert erbb2.validation.failed_checks == ["Amplified genes per tumour"]
    assert erbb2.validation.validated is False
    # Even on a result labelled before the failure was recorded.
    r = results.tool_results["gene_cn"]
    labelled = r.model_copy(update={"qc_flags": [*r.qc_flags, vs.BY_CALL_FLAG]})
    results = results.model_copy(
        update={"tool_results": {**results.tool_results, "gene_cn": labelled}}
    )
    assert finalise_findings(results, [erbb2])[0].validation.validated is False
    _, values = build_summary(results, Pseudonyms())
    assert values["gene_cn.genes.ERBB2.state"].validated is False
