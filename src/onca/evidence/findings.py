"""Findings derived from a tool's stored result plus the profile (tools without their own
evidence), and findings for tools that were skipped or failed."""

from __future__ import annotations

from onca.agent.summaries import FAILED_REASON, SKIPPED_REASON
from onca.evidence.model import Finding, Pointer, Sensitivity, Source, make_finding
from onca.models import TumourProfile
from onca.tools.base import ToolResult, ToolStatus
from onca.tools.cin_signatures import WITHHELD_REASON
from onca.tools.genome_state import (
    autosomal_segments,
    fraction_genome_altered,
    ploidy_and_baseline,
)
from onca.tools.loh import loh_fractions
from onca.tools.wgii import wgii_value

CIN_SENSITIVITY_NOTE = (
    "CIN signatures do not use ploidy or purity; sensitivity checks are not run for them in "
    "this version"
)


def _segments(filter_: str) -> Pointer:
    return Pointer(table="segments", key_column="segment_id", filter=filter_)


def _ploidy_findings(result: ToolResult, profile: TumourProfile) -> list[Finding]:
    segs = autosomal_segments(profile)
    ploidy, baseline = ploidy_and_baseline(profile)
    columns = ["total_cn"]
    if result.data.get("ploidy_source") == "caller":
        columns.append("caller ploidy")
    findings = [
        make_finding(
            kind="ploidy",
            value=ploidy,
            id="ploidy",
            title="Ploidy",
            tool=result.tool_name,
            rule=(
                "length-weighted mean autosomal copy number (or the caller's ploidy when supplied)"
            ),
            evidence=[_segments("autosomal segments")],
            source=Source(input_columns=columns, citation=""),
        ),
        make_finding(
            kind="fraction",
            value=fraction_genome_altered(segs, baseline),
            id="fga",
            title="Fraction of the genome altered",
            tool=result.tool_name,
            rule=(
                "share of the autosomal genome whose rounded copy number differs from the baseline"
            ),
            evidence=[_segments("autosomal segments with state gain or loss")],
            source=Source(input_columns=["total_cn"], citation=""),
        ),
    ]
    if (purity := result.data.get("purity")) is not None:
        findings.append(
            make_finding(
                kind="purity",
                value=purity,
                id="purity",
                title="Tumour purity",
                tool=result.tool_name,
                rule="supplied by the caller or user; Onca does not estimate purity",
                source=Source(input_columns=["purity"], citation=""),
            )
        )
    return findings


def _wgii_findings(result: ToolResult, profile: TumourProfile) -> list[Finding]:
    _, baseline = ploidy_and_baseline(profile)
    wgii, _ = wgii_value(autosomal_segments(profile), baseline)
    return [
        make_finding(
            kind="wgii",
            value=wgii,
            id="wgii",
            title="Weighted genome instability index",
            tool=result.tool_name,
            rule=result.provenance.citation,
            evidence=[_segments("autosomal segments")],
            source=Source(input_columns=["total_cn"], citation=""),
        )
    ]


def _loh_findings(result: ToolResult, profile: TumourProfile) -> list[Finding]:
    loh, homdel = loh_fractions(autosomal_segments(profile))
    return [
        make_finding(
            kind="fraction",
            value=loh,
            id="loh_fraction",
            title="Loss of heterozygosity",
            tool=result.tool_name,
            rule=(
                "share of the autosomal genome with known alleles where the minor allele has "
                "copy number below 0.5 and the total is at least 0.5"
            ),
            evidence=[_segments("autosomal segments with loh true")],
            source=Source(input_columns=["total_cn", "minor_cn"], citation=""),
        ),
        make_finding(
            kind="fraction",
            value=homdel,
            id="homdel_fraction",
            title="Homozygous deletions",
            tool=result.tool_name,
            rule="share of the autosomal genome with total copy number below 0.5",
            evidence=[_segments("autosomal segments with total_cn below 0.5")],
            source=Source(input_columns=["total_cn"], citation=""),
        ),
    ]


def _cin_findings(result: ToolResult) -> list[Finding]:
    citation = result.provenance.citation
    common = {
        "tool": result.tool_name,
        "rule": "signature activity from the Drews et al. 2022 method",
        "source": Source(input_columns=["total_cn"], citation=citation),
        "sensitivity": Sensitivity(status="not_checked", note=CIN_SENSITIVITY_NOTE),
    }
    findings = [
        make_finding(
            kind="activity",
            value=activity,
            id=f"cin:{sig}",
            title=f"CIN signature {sig.removeprefix('CX')} ({sig})",
            evidence=[_segments("all segments")],
            **common,
        )
        for sig, activity in result.data.get("activities", {}).items()
    ]
    findings += [
        make_finding(
            kind="activity",
            value=None,
            id=f"cin:{sig}",
            title=f"CIN signature {sig.removeprefix('CX')} ({sig})",
            status="withheld",
            reason=WITHHELD_REASON,
            **common,
        )
        for sig in result.data.get("withheld", {})
    ]
    return findings


def data_findings(result: ToolResult, profile: TumourProfile) -> list[Finding]:
    """Findings for an OK result of a tool that does not return its own evidence. Values are
    recomputed at full precision with the tool's own formula helpers; wgd, aneuploidy and
    gene_cn return their findings as ToolOutput.evidence instead."""
    if result.status is not ToolStatus.OK:
        return []
    if result.tool_name == "ploidy":
        return _ploidy_findings(result, profile)
    if result.tool_name == "wgii":
        return _wgii_findings(result, profile)
    if result.tool_name == "loh":
        return _loh_findings(result, profile)
    if result.tool_name == "cin_signatures":
        return _cin_findings(result)
    return []


def skipped_findings(result: ToolResult) -> list[Finding]:
    """One finding for a skipped or failed tool, with its reason and no evidence rows. The
    local reason is included because the bundle stays on this machine."""
    skipped = result.status is ToolStatus.SKIPPED
    fixed = SKIPPED_REASON if skipped else FAILED_REASON
    reason = fixed if result.reason is None else f"{fixed} Local reason: {result.reason}"
    return [
        Finding(
            id=result.tool_name,
            title=result.title,
            tool=result.tool_name,
            status="skipped" if skipped else "failed",
            reason=reason,
        )
    ]
