"""Where each changed gene and region is shown in the report, and the placement facts the
evidence tables carry (arm, base copy number, peaks). Every changed gene must have a home."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

from onca.evidence.bundle import EvidenceError
from onca.evidence.model import Finding, Pointer, Sensitivity, Validation

CHANGED = ("gain", "loss", "amplification", "deep_deletion")
PEAK_MARGIN = 1.0


def _num(value: Any) -> float | None:
    try:
        return None if value in (None, "") else float(value)
    except (TypeError, ValueError):
        return None


def _names(value: Any) -> list[str]:
    if isinstance(value, str):
        return [v for v in value.split(";") if v]
    return [str(v) for v in value or []]


def gene_arm(gene: Mapping[str, Any], arms: Sequence[Mapping[str, Any]]) -> str | None:
    """The arm whose span holds the gene's midpoint, or None."""
    mid = (float(gene["start"]) + float(gene["end"])) / 2
    for a in arms:
        if str(a["chromosome"]) == str(gene["chromosome"]) and (
            float(a["start"]) <= mid <= float(a["end"])
        ):
            return str(a["arm"])
    return None


def _gene_cns(
    gene: Mapping[str, Any], segments: Sequence[Mapping[str, Any]]
) -> list[tuple[float, int]]:
    """(total_cn, overlap_bp) of the segments under the gene."""
    lo, hi = int(float(gene["start"])), int(float(gene["end"]))
    out = []
    for s in segments:
        if str(s["chromosome"]) != str(gene["chromosome"]):
            continue
        ov = min(hi, int(float(s["end"]))) - max(lo, int(float(s["start"]))) + 1
        if ov > 0 and (cn := _num(s["total_cn"])) is not None:
            out.append((cn, ov))
    return out


def place_genes(
    genes: Sequence[Mapping[str, Any]],
    arms: Sequence[Mapping[str, Any]],
    regions: Sequence[Mapping[str, Any]],
    segments: Sequence[Mapping[str, Any]],
    findings: Sequence[Finding],
) -> list[dict[str, Any]]:
    """Genes with arm, arm_call, state_share, other_cn and shown_in added."""
    arm_call = {str(a["arm"]): str(a.get("call") or "") for a in arms}
    arm_ok = {f.id: f for f in findings if f.status == "ok" and f.call in ("gain", "loss")}
    out = []
    for g in genes:
        row = dict(g)
        arm = gene_arm(g, arms)
        row["arm"] = arm or ""
        row["arm_call"] = arm_call.get(arm or "", "")
        share, other = None, ""
        cns = _gene_cns(g, segments)
        if cns:
            low = min(cn for cn, _ in cns)
            share = sum(ov for cn, ov in cns if cn == low) / sum(ov for _, ov in cns)
            other = ";".join(f"{cn:.2f}" for cn in sorted({cn for cn, _ in cns if cn != low}))
        row["state_share"], row["other_cn"] = share, other
        state = str(g.get("state"))
        home = ""
        if state in CHANGED:
            if g.get("region_id"):
                home = f"region:{g['region_id']}"
            elif arm and (f := arm_ok.get(f"arm:{arm}")) is not None and f.call == state:
                home = f"arm:{arm}"
            else:
                home = f"genes_other:{g['chromosome']}"
        row["shown_in"] = home
        out.append(row)
    return out


def _weighted_median(pairs: Sequence[tuple[float, float]]) -> float:
    """Smallest value at which the cumulative weight reaches half the total."""
    total = sum(w for _, w in pairs)
    run = 0.0
    for v, w in sorted(pairs):
        run += w
        if run >= total / 2:
            return v
    return pairs[-1][0]


def place_regions(
    regions: Sequence[Mapping[str, Any]],
    arms: Sequence[Mapping[str, Any]],
    segments: Sequence[Mapping[str, Any]],
) -> list[dict[str, Any]]:
    """Regions with arms, arm_calls, base_cn and (amplification only) peaks added."""
    by_id = {str(s["segment_id"]): s for s in segments}
    out = []
    for r in regions:
        row = dict(r)
        lo, hi = float(r["start"]), float(r["end"])
        hit = [
            a
            for a in arms
            if str(a["chromosome"]) == str(r["chromosome"])
            and float(a["start"]) <= hi
            and lo <= float(a["end"])
        ]
        row["arms"] = ";".join(str(a["arm"]) for a in hit)
        row["arm_calls"] = ";".join(str(a.get("call") or "") for a in hit)
        segs = [by_id[i] for i in _names(r.get("segment_ids")) if i in by_id]
        pairs = [(float(s["total_cn"]), float(s["length_bp"])) for s in segs]
        if pairs:
            base = _weighted_median(pairs)
            row["base_cn"] = f"{base:.2f}"
            peaks = [
                f"{s['segment_id']}:{float(s['total_cn']):.2f}"
                for s in segs
                if r["type"] == "amplification" and float(s["total_cn"]) >= base + PEAK_MARGIN
            ]
        else:
            row["base_cn"], peaks = "", []
        row["peaks"] = ";".join(peaks)
        out.append(row)
    return out


def other_genes_findings(genes: Sequence[Mapping[str, Any]]) -> list[Finding]:
    """One finding per chromosome with changed genes shown in no arm or region entry."""
    by_chrom: dict[str, list[str]] = {}
    for g in genes:
        for home in _names(g.get("shown_in")):
            if home.startswith("genes_other:"):
                by_chrom.setdefault(home.removeprefix("genes_other:"), []).append(str(g["symbol"]))
    return [
        Finding(
            id=f"genes_other:{chrom}",
            title=f"Other changed genes on chr{chrom}",
            tool="gene_cn",
            status="ok",
            call=None,
            value=len(symbols),
            display=str(len(symbols)),
            precision_basis="a count",
            rule="changed panel genes not shown in an arm or region entry",
            evidence=[Pointer(table="genes", key_column="symbol", keys=symbols)],
            sensitivity=Sensitivity(
                status="not_checked", note="a list; each gene's own entry carries its tests"
            ),
            validation=Validation(
                validated=False,
                method="not_validated",
                method_reason="gene gain/loss calls are not validated",
                calculated_correctly="see each gene",
                independent_evidence="see each gene",
            ),
        )
        for chrom, symbols in by_chrom.items()
    ]


def unchanged_genes_finding(genes: Sequence[Mapping[str, Any]]) -> Finding:
    neutral = [str(g["symbol"]) for g in genes if g.get("state") == "neutral"]
    not_assessed = sum(1 for g in genes if g.get("state") in ("not_assessed", "not_covered"))
    display = (
        f"{len(neutral)} of {len(genes)} with no copy-number change detected at segment resolution"
    )
    if not_assessed:
        display += f"; {not_assessed} not assessed (X/Y genes, or no segment covers them)"
    return Finding(
        id="genes_unchanged",
        title="Panel genes with no copy-number change detected",
        tool="gene_cn",
        status="ok",
        call=None,
        value=len(neutral),
        display=display,
        precision_basis="a count",
        rule="panel genes whose state is neutral",
        evidence=[Pointer(table="genes", key_column="symbol", keys=neutral)],
        sensitivity=Sensitivity(status="not_checked", note="a list"),
        validation=Validation(validated=False, method="not_applicable"),
    )


def check_gene_homes(genes: Sequence[Mapping[str, Any]], findings: Sequence[Finding]) -> None:
    """Fail the build when a changed gene has no place in the report."""
    ids = {f.id for f in findings}
    bad = []
    for g in genes:
        homes = _names(g.get("shown_in"))
        if g.get("state") in CHANGED and (not homes or any(h not in ids for h in homes)):
            bad.append(str(g["symbol"]))
    if bad:
        raise EvidenceError(
            "damaged", f"Changed genes with no place in the report: {', '.join(bad)}"
        )
