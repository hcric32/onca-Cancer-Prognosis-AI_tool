"""Run every tool once, assemble results.json content and the evidence bundle from the same pass
(spec §4). results.json content is identical to what analysis.run_analysis has always produced."""

from __future__ import annotations

import logging
import math
from collections.abc import Mapping, Sequence
from datetime import UTC, datetime
from typing import Any, Literal

from onca import __version__, validation_status
from onca.analysis import CUSTOM_PARAMS_FLAG, params_from_results
from onca.capability import assess_capabilities
from onca.errors import InsufficientDataError
from onca.evidence.bundle import EvidenceError
from onca.evidence.findings import data_findings, skipped_findings
from onca.evidence.model import (
    COLUMNS,
    EvidenceBundle,
    Finding,
    Manifest,
    TableInfo,
    TableName,
    ToolEvidence,
)
from onca.evidence.placement import (
    check_gene_homes,
    other_genes_findings,
    place_genes,
    place_regions,
    unchanged_genes_finding,
)
from onca.evidence.segments import segments_table
from onca.evidence.sensitivity import add_sensitivity
from onca.evolution.reading import assess_evolution
from onca.how_common import compute_how_common, load_not_doubled_arms
from onca.ingest.annotated import AnnotatedSet
from onca.ingest.mutations import MutationSet
from onca.models import TumourProfile
from onca.qc import QCVerdict, assess_quality, finding_warnings
from onca.reference.store import ReferenceStore, compare_results
from onca.results import AnalysisResults
from onca.subclonal import backend
from onca.subclonal.evidence import subclonal_with_table
from onca.tools.base import (
    INPUT_OUTSIDE_VALIDATION,
    Param,
    Tool,
    ToolResult,
    ToolStatus,
    execute_tool_with_evidence,
)
from onca.tools.cin_signatures import partly_rounded
from onca.tools.genome_state import ploidy_and_baseline
from onca.two_hit.rules import compute_two_hit
from onca.type_panel import load_type_panel
from onca.type_panel_compute import amplification_count, compute_type_panel
from onca.validation_wording import label_pair, not_tested, result_labels

DEFAULT_BASELINE = 2
DERIVATION_FAILED = "Evidence could not be derived for this tool."

log = logging.getLogger(__name__)


def _label(tool: Tool, result: ToolResult, overrides: Mapping[str, Param]) -> ToolResult:
    """Mark a result's validation status: custom parameters, unvalidated method or input
    outside validation (each as before; gene_cn without custom parameters or a failed check on
    its tool key gets BY_CALL_FLAG and, instead of the not-validated note, the call-type note
    or, for input outside validation, the outside-validated-input note), then, after
    them, a failed known-biology check, then the tool's caveat. A failed check adds its note;
    it never replaces another."""
    failed = validation_status.tool_has_failed_check(tool.name)
    if overrides and result.status is ToolStatus.OK:
        result = validation_status.mark_unvalidated(result, validation_status.CUSTOM_PARAMS_NOTE)
        result = result.model_copy(update={"qc_flags": [*result.qc_flags, CUSTOM_PARAMS_FLAG]})
    elif (
        tool.name == "gene_cn"
        and not validation_status.failed_checks("gene_cn")
        and result.status is ToolStatus.OK
    ):
        # Validated by call type (spec §5.2): the tool as a whole stays mixed, so
        # method_not_validated is kept; its summary says which call types are validated.
        # A failure on one call type's key is applied to that call's findings and values
        # only; one on the gene_cn tool key itself blocks the split.
        note = (
            validation_status.OUTSIDE_VALIDATED_INPUT_NOTE
            if INPUT_OUTSIDE_VALIDATION in result.qc_flags
            else validation_status.gene_cn_call_note()
        )
        result = validation_status.mark_unvalidated(result, note)
        result = result.model_copy(
            update={"qc_flags": [*result.qc_flags, validation_status.BY_CALL_FLAG]}
        )
    elif not validation_status.tool_validated(tool.name):
        result = validation_status.mark_unvalidated(result)
    elif INPUT_OUTSIDE_VALIDATION in result.qc_flags:
        result = validation_status.mark_unvalidated(
            result, validation_status.OUTSIDE_VALIDATED_INPUT_NOTE
        )
    if failed:
        result = validation_status.mark_unvalidated(result, validation_status.FAILED_CHECK_NOTE)
    if caveat := validation_status.tool_caveat(tool.name):
        result = validation_status.add_caveat(result, caveat)
    if result.status is ToolStatus.OK:
        supplied = tool.name == "ploidy" and result.data.get("ploidy_source") == "caller"
        labels = result_labels(
            tool.name,
            result.qc_flags,
            supplied=supplied,
            partly_rounded=partly_rounded(result.summary),
        )
        result = result.model_copy(update={"labels": labels})
    return result


def _numeric_params(params: Mapping[str, Param]) -> dict[str, float]:
    return {
        k: float(v)
        for k, v in params.items()
        if isinstance(v, int | float) and not isinstance(v, bool)
    }


# Findings whose value is a feature with its own validation-status key.
FINDING_FEATURES = {
    "fga": "ploidy.fraction_genome_altered",
    "wgd": "wgd.fraction_major_cn_ge_2",
}


def finding_feature(finding_id: str) -> str | None:
    """The validation-status feature key of a finding's value, if it has one."""
    if finding_id.startswith("cin:"):
        return f"cin_signatures.{finding_id[4:]}"
    return FINDING_FEATURES.get(finding_id)


def _check_key(f: Finding) -> str | None:
    """The status key a finding's failed checks are looked up under (besides its tool's): its
    feature's, or for a gene or region call of gene_cn, its call type's."""
    kind = f.id.partition(":")[0]
    if f.tool == "gene_cn" and f.call is not None:
        if kind == "region":
            return validation_status.REGION_CALL_KEYS.get(f.call)
        if kind == "gene":
            return validation_status.GENE_CALL_KEYS.get(f.call)
    return finding_feature(f.id)


def _failed_checks(f: Finding, region_genes: Mapping[str, Sequence[str]]) -> list[str]:
    """The failed known-biology checks shown on a finding: its gene's (a region's: any of its
    genes'), its arm's, its feature's or call type's, and the tool's unscoped ones."""
    kind, _, key = f.id.partition(":")
    genes: Sequence[str] = ()
    if kind == "gene":
        genes = [key]
    elif kind == "region":
        genes = region_genes.get(key, ())
    arm = key if kind == "arm" else None
    names = validation_status.finding_failed_checks(
        f.tool, feature=_check_key(f), genes=genes, arm=arm
    )
    if kind == "region" and f.tool == "gene_cn" and f.call in validation_status.GENE_CALL_KEYS:
        # Known-biology region checks are still filed under the gene call keys.
        names += validation_status.finding_failed_checks(
            f.tool, feature=validation_status.GENE_CALL_KEYS[f.call], genes=genes
        )
    return list(dict.fromkeys(names))


def _finding_validated(
    f: Finding,
    r: ToolResult,
    failed: Sequence[str],
    region_genes: Mapping[str, Sequence[str]],
    *,
    ignore_checks: bool = False,
) -> bool:
    """A gene finding of gene_cn takes its call type's status (spec §5.2); a finding whose
    value is a feature with its own entry takes that entry's; any other its tool's.
    ``ignore_checks``: what the answer would be with no failed known-biology check recorded
    (the method alone)."""
    if failed and not ignore_checks:
        return False
    kind, _, gene = f.id.partition(":")
    if f.tool == "gene_cn" and kind == "gene":
        return f.call is not None and validation_status.gene_call_result_validated(
            r.qc_flags, f.call, gene, ignore_failed_checks=ignore_checks
        )
    if f.tool == "gene_cn" and kind == "region":
        chromosome = gene.partition("-")[2].partition("-")[0]
        return f.call is not None and validation_status.region_result_validated(
            r.qc_flags,
            f.call,
            chromosome,
            region_genes.get(gene, ()),
            ignore_failed_checks=ignore_checks,
        )
    feature = finding_feature(f.id)
    if feature is not None:
        method_validated = (
            validation_status.feature_method_validated(feature)
            if ignore_checks
            else validation_status.feature_validated(feature)
        )
    else:
        method_validated = (
            validation_status.tool_method_validated(f.tool)
            if ignore_checks
            else validation_status.tool_validated(f.tool)
        )
    if ignore_checks:
        # The result's method_not_validated flag may have been set by a failed check alone
        # (see _label); judge the method by its other causes.
        flagged = CUSTOM_PARAMS_FLAG in r.qc_flags or INPUT_OUTSIDE_VALIDATION in r.qc_flags
        return not flagged and validation_status.tool_method_validated(f.tool) and method_validated
    return "method_not_validated" not in r.qc_flags and method_validated


def _validation_note(f: Finding, custom: bool) -> str | None:
    if custom:
        return validation_status.CUSTOM_PARAMS_NOTE.strip()
    kind, _, key = f.id.partition(":")
    chromosome = key.partition("-")[2].partition("-")[0]
    if (
        f.tool == "gene_cn"
        and kind == "region"
        and chromosome not in validation_status.AUTOSOME_NAMES
    ):
        return validation_status.SEX_CHROMOSOME_REGION_NOTE
    return None


def _input(f: Finding, results: AnalysisResults) -> Literal["supplied", "computed"]:
    """Purity is always supplied (Onca never estimates it); ploidy only when the caller gave it."""
    if f.id == "purity":
        return "supplied"
    if f.id == "ploidy":
        ploidy = results.tool_results.get("ploidy")
        data = ploidy.data if ploidy is not None else None
        if data is not None and data.get("ploidy_source") == "caller":
            return "supplied"
    return "computed"


def _method(
    f: Finding,
    r: ToolResult,
    region_genes: Mapping[str, Sequence[str]],
    input_: str,
    note: str | None,
) -> tuple[Literal["validated", "not_validated", "not_applicable"], str | None]:
    """Whether the method is validated for this finding, ignoring failed known-biology checks
    (those are the biology part), and why not."""
    if input_ == "supplied":
        return "not_applicable", None
    if _finding_validated(f, r, (), region_genes, ignore_checks=True):
        return "validated", None
    if CUSTOM_PARAMS_FLAG in r.qc_flags:
        return "not_validated", "custom settings"
    if INPUT_OUTSIDE_VALIDATION in r.qc_flags:
        return "not_validated", "input outside validation"
    if note == validation_status.SEX_CHROMOSOME_REGION_NOTE:
        return "not_validated", "not validated on chrX/Y"
    kind = f.id.partition(":")[0]
    if f.tool == "gene_cn" and kind in ("gene", "region") and f.call is not None:
        call_ok = (
            validation_status.gene_call_method_validated(f.call)
            if kind == "gene"
            else validation_status.region_call_method_validated(f.call)
        )
        if not call_ok:
            return "not_validated", f"{kind} {f.call.replace('_', ' ')} calls are not validated"
    return "not_validated", None


def _label_key(f: Finding) -> str:
    """The status key whose recorded checks a finding's labels come from. Not
    ``finding_feature``: the "wgd" finding is the doubling call, though its value is the share of
    the genome with two or more copies of one allele, which has better support; and the CIN
    check covered every signature under the tool's own key."""
    kind = f.id.partition(":")[0]
    if f.tool == "gene_cn" and f.call is not None:
        if kind == "region":
            return validation_status.REGION_CALL_KEYS.get(f.call, f.tool)
        if kind == "gene":
            return validation_status.GENE_CALL_KEYS.get(f.call, f.tool)
    return FINDING_FEATURES["fga"] if f.id == "fga" else f.tool


def _finding_labels(
    f: Finding, r: ToolResult, input_: str, note: str | None
) -> tuple[str | None, str | None]:
    """ "Calculated correctly" and "independent evidence" for one finding; none without a result
    or for a supplied value."""
    if f.status != "ok" or input_ == "supplied":
        return None, None
    if note == validation_status.SEX_CHROMOSOME_REGION_NOTE:
        return not_tested(note)
    return label_pair(
        _label_key(f),
        custom=CUSTOM_PARAMS_FLAG in r.qc_flags,
        outside=INPUT_OUTSIDE_VALIDATION in r.qc_flags,
        partly_rounded=partly_rounded(r.summary),
    )


def _check_counts(f: Finding, region_genes: Mapping[str, Sequence[str]]) -> tuple[int, int]:
    """(passed, total) known-biology checks that concern a finding (the places and scoping of
    ``_failed_checks``)."""
    kind, _, key = f.id.partition(":")
    genes: Sequence[str] = ()
    if kind == "gene":
        genes = [key]
    elif kind == "region":
        genes = region_genes.get(key, ())
    also = None
    if kind == "region" and f.tool == "gene_cn" and f.call in validation_status.GENE_CALL_KEYS:
        also = validation_status.GENE_CALL_KEYS[f.call]
    return validation_status.finding_check_counts(
        f.tool,
        feature=_check_key(f),
        genes=genes,
        arm=key if kind == "arm" else None,
        also_feature=also,
    )


def _region_genes(regions: Sequence[Mapping[str, Any]]) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for r in regions:
        genes = r.get("genes") or []
        out[str(r["region_id"])] = genes.split(";") if isinstance(genes, str) else list(genes)
    return out


def live_failed_checks(f: Finding, bundle: EvidenceBundle) -> list[str]:
    """The failed known-biology checks to show on a saved finding: those frozen into the bundle
    when the analysis was made, plus any that concern it now. Saved folders are never
    rewritten, so every display surface uses this union."""
    live = _failed_checks(f, _region_genes(bundle.tables.get("regions", [])))
    return list(dict.fromkeys([*f.validation.failed_checks, *live]))


def finalise_findings(
    results: AnalysisResults,
    findings: Sequence[Finding],
    region_genes: Mapping[str, Sequence[str]] | None = None,
) -> list[Finding]:
    """Fill each finding's tool_version, result_id, source params and citation, and validation
    from its tool's result and the failed known-biology checks that concern it
    (``region_genes``: region_id -> genes, for region findings)."""
    out: list[Finding] = []
    for f in findings:
        r = results.tool_results[f.tool]
        source = f.source.model_copy(
            update={
                "params": _numeric_params(r.provenance.params),
                "citation": f.source.citation or r.provenance.citation,
            }
        )
        custom = CUSTOM_PARAMS_FLAG in r.qc_flags
        failed = _failed_checks(f, region_genes or {})
        note = _validation_note(f, custom)
        input_ = _input(f, results)
        method, method_reason = _method(f, r, region_genes or {}, input_, note)
        # The tool's biology checks say nothing about a value the user supplied.
        passed, total = (0, 0) if input_ == "supplied" else _check_counts(f, region_genes or {})
        calculated, independent = _finding_labels(f, r, input_, note)
        validation = f.validation.model_copy(
            update={
                "validated": _finding_validated(f, r, failed, region_genes or {}),
                "failed_checks": failed,
                "caveat": validation_status.tool_caveat(f.tool),
                "note": note,
                "method": method,
                "method_reason": method_reason,
                "biology_passed": passed,
                "biology_total": total,
                "input": input_,
                "calculated_correctly": calculated,
                "independent_evidence": independent,
            }
        )
        out.append(
            f.model_copy(
                update={
                    "tool_version": r.provenance.tool_version,
                    "result_id": r.result_id,
                    "source": source,
                    "validation": validation,
                    "qc_warnings": finding_warnings(results.qc, f),
                }
            )
        )
    return out


def _snv_rows(table: Any) -> list[dict[str, Any]]:
    """The joined SNV table as evidence rows (local data only: it holds positions)."""
    rows: list[dict[str, Any]] = []
    for r in table.itertuples(index=False):
        ref, _, alt = str(r.mutation_id).split(":", 2)[2].partition(">")
        ccf = None if math.isnan(r.ccf) else float(r.ccf)
        rows.append(
            {
                "chromosome": str(r.chromosome),
                "position": int(r.position),
                "ref": ref,
                "alt": alt,
                "ref_count": int(r.ref_counts),
                "alt_count": int(r.alt_counts),
                "major_cn": int(r.major_cn),
                "minor_cn": int(r.minor_cn),
                "ccf": ccf,
            }
        )
    return rows


def _rows(
    collected: Mapping[str, ToolEvidence | None], table: Literal["arms", "genes", "regions"]
) -> list[dict[str, Any]]:
    return [row for ev in collected.values() if ev is not None for row in getattr(ev, table)]


def _bundle_for(
    results: AnalysisResults,
    profile: TumourProfile,
    tools: Sequence[Tool],
    collected: dict[str, ToolEvidence | None],
    params: Mapping[str, Mapping[str, Param]],
    sensitivity: bool,
    snvs: Sequence[dict[str, Any]] = (),
) -> EvidenceBundle:
    """Findings, tables and (optionally) sensitivity checks from one pass over the tools."""
    try:
        ploidy, baseline = ploidy_and_baseline(profile)
    except InsufficientDataError:
        ploidy, baseline = float(DEFAULT_BASELINE), DEFAULT_BASELINE
    findings: list[Finding] = []
    for name, r in results.tool_results.items():
        try:
            if r.status is not ToolStatus.OK:
                findings += skipped_findings(r)
            elif (ev := collected.get(name)) is not None:
                findings += ev.findings
            else:
                findings += data_findings(r, profile)
        except Exception:
            log.exception("Evidence derivation failed for tool %s", name)
            collected[name] = None
            findings.append(
                Finding(
                    id=name,
                    title=r.title,
                    tool=name,
                    status="failed",
                    reason=DERIVATION_FAILED,
                )
            )
    regions = _rows(collected, "regions")
    findings = finalise_findings(results, findings, _region_genes(regions))
    segments = segments_table(profile, baseline, ploidy)
    arms = _rows(collected, "arms")
    regions = place_regions(regions, arms, segments)
    genes = place_genes(_rows(collected, "genes"), arms, regions, segments, findings)
    new = other_genes_findings(genes)
    if genes:
        new.append(unchanged_genes_finding(genes))
    if (gene_result := results.tool_results.get("gene_cn")) is not None:
        new = [
            f.model_copy(
                update={
                    "tool_version": gene_result.provenance.tool_version,
                    "result_id": gene_result.result_id,
                    "source": f.source.model_copy(
                        update={"citation": gene_result.provenance.citation}
                    ),
                }
            )
            for f in new
        ]
    findings = [*findings, *new]
    check_gene_homes(genes, findings)
    tables: dict[TableName, list[dict[str, Any]]] = {
        "segments": segments,
        "arms": arms,
        "genes": genes,
        "regions": regions,
        "sensitivity": [],
        "snvs": list(snvs),
    }
    evidence_bundle = EvidenceBundle(
        manifest=Manifest(
            onca_version=__version__,
            created_at=results.created_at,
            tables={k: TableInfo(rows=len(v), columns=COLUMNS[k]) for k, v in tables.items()},
            sensitivity_grid=[],
        ),
        findings=findings,
        tables=tables,
    )
    if sensitivity:
        evidence_bundle = add_sensitivity(evidence_bundle, profile, tools, params)
    return evidence_bundle


def run_analysis_with_evidence(
    profile: TumourProfile,
    tools: Sequence[Tool],
    cancer_type: str | None = None,
    created_at: str | None = None,
    reference: ReferenceStore | None = None,
    params: Mapping[str, Mapping[str, Param]] | None = None,
    sensitivity: bool = True,
    *,
    bundle: bool = True,
    mutations: MutationSet | None = None,
    annotated: AnnotatedSet | None = None,
    assay: str = "not_stated",
    user_purity: bool = False,
    quality: QCVerdict | Literal["assess"] | None = "assess",
) -> tuple[AnalysisResults, EvidenceBundle]:
    """``user_purity``: the profile's purity was given by the user (it wins over the caller's).
    ``annotated``: the same mutation file read for the two-hit check, which runs without it too.
    ``quality``: a verdict to use instead of assessing ``profile`` (a chat re-run on some
    chromosomes keeps the whole input's; None when that input was never checked)."""
    collected: dict[str, ToolEvidence | None] = {}
    tool_results: dict[str, ToolResult] = {}
    for t in tools:
        overrides = (params or {}).get(t.name, {})
        result, ev = execute_tool_with_evidence(t, profile, overrides)
        tool_results[t.name] = _label(t, result, overrides)
        collected[t.name] = ev
    wgd = tool_results.get("wgd")
    wgd_call = (
        wgd.data.get("wgd")
        if wgd is not None and wgd.status is ToolStatus.OK and wgd.data is not None
        else None
    )
    normalised_type = cancer_type.strip().upper() if cancer_type else None
    qc = (
        assess_quality(profile, wgd_call if isinstance(wgd_call, bool) else None)
        if quality == "assess"
        else quality
    )
    results = AnalysisResults(
        onca_version=__version__,
        created_at=created_at or datetime.now(UTC).isoformat(timespec="seconds"),
        sample_label=profile.sample_label,
        cancer_type=normalised_type,
        build=profile.build,
        source_format=profile.source_format,
        input_sha256=profile.input_sha256,
        ingest_notes=list(profile.ingest_notes),
        capability=assess_capabilities(profile, tools),
        tool_results=tool_results,
        qc=qc,
        evolution=assess_evolution(profile, tool_results, normalised_type, qc),
    )
    aneuploidy_ev, gene_ev = collected.get("aneuploidy"), collected.get("gene_cn")
    arm_rows = aneuploidy_ev.arms if aneuploidy_ev is not None else []
    try:
        ploidy_baseline: int | None = ploidy_and_baseline(profile)[1]
    except InsufficientDataError:
        ploidy_baseline = None
    results = results.model_copy(
        update={
            "type_panel": compute_type_panel(
                results,
                profile,
                arm_rows,
                amplification_count(gene_ev.regions) if gene_ev is not None else None,
                load_type_panel(),
            ),
            "how_common": compute_how_common(
                results, arm_rows, ploidy_baseline, load_not_doubled_arms()
            ),
        }
    )
    snv_rows: list[dict[str, Any]] = []
    results = results.model_copy(update={"mutations_given": mutations is not None})
    if mutations is not None:
        try:
            ploidy: float | None = ploidy_and_baseline(profile)[0]
        except InsufficientDataError:
            ploidy = None
        subclonal, snv_table = subclonal_with_table(
            profile,
            mutations,
            ploidy,
            qc,
            assay,
            run=backend.run_pyclone,  # looked up now, so a test can replace it
            user_purity=user_purity,
        )
        results = results.model_copy(
            update={
                "subclonal": subclonal,
                "ingest_notes": [*results.ingest_notes, *subclonal.notes],
            }
        )
        if snv_table is not None:
            snv_rows = _snv_rows(snv_table)
    results = results.model_copy(
        update={
            "two_hit": compute_two_hit(profile, annotated, assay, qc),
            "ingest_notes": [
                *results.ingest_notes,
                *(annotated.notes if annotated is not None else ()),
            ],
        }
    )
    if reference is not None:
        results = results.model_copy(
            update={
                "reference": reference.manifest,
                "cancer_type_in_reference": (
                    reference.has_cancer_type(results.cancer_type) if results.cancer_type else None
                ),
                "reference_comparisons": compare_results(results, reference),
            }
        )

    if not bundle:
        empty_tables: dict[TableName, list[dict[str, Any]]] = {k: [] for k in COLUMNS}
        return results, EvidenceBundle(
            manifest=Manifest(
                onca_version=__version__,
                created_at=results.created_at,
                tables={k: TableInfo(rows=0, columns=COLUMNS[k]) for k in empty_tables},
                sensitivity_grid=[],
            ),
            findings=[],
            tables=empty_tables,
        )

    return results, _bundle_for(
        results, profile, tools, collected, params or {}, sensitivity, snv_rows
    )


MISMATCH_MESSAGE = (
    "results.json was produced by a different Onca version or settings; re-run `onca analyse`."
)


def rebuild_evidence(
    results: AnalysisResults, profile: TumourProfile, tools: Sequence[Tool]
) -> EvidenceBundle:
    """Rebuild the evidence bundle for an existing results.json from its input file.

    Every tool except cin_signatures is re-run with the stored parameters and must reproduce the
    stored data exactly; CIN findings come from the stored result."""
    params = params_from_results(results)
    collected: dict[str, ToolEvidence | None] = {}
    for t in tools:
        if t.name == "cin_signatures":
            continue
        stored = results.tool_results.get(t.name)
        if stored is None:
            raise EvidenceError("mismatch", MISMATCH_MESSAGE)
        result, ev = execute_tool_with_evidence(t, profile, params.get(t.name, {}))
        if result.data != stored.data:
            raise EvidenceError("mismatch", MISMATCH_MESSAGE)
        collected[t.name] = ev
    return _bundle_for(results, profile, tools, collected, params, sensitivity=True)
