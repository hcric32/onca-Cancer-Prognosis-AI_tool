"""Evidence for the 12 pre-registered eval tumours (needs ~/onca-data; marked reference)."""

from itertools import pairwise

import pandas as pd
import pytest

from onca import params as P
from onca.annotation import arms
from onca.config import data_dir
from onca.evidence.build import run_analysis_with_evidence
from onca.tools.registry import default_tools
from tests.agent_eval.cases import ascat_profile, gold_names
from tests.test_cin_signatures import FakeBackend

pytestmark = pytest.mark.reference

RAW = data_dir() / "reference" / "raw" / "ascat_tcga_hg19"


@pytest.mark.parametrize("idx", range(12))
def test_every_finding_has_evidence_or_status_and_is_consistent(idx: int) -> None:
    summary = pd.read_csv(RAW / "summary.tsv", sep="\t", dtype={"WGD": str})
    name, ct, _ = gold_names(summary)[idx]
    results, bundle = run_analysis_with_evidence(
        ascat_profile(RAW, summary, name), default_tools(FakeBackend()), cancer_type=ct
    )
    for f in bundle.findings:
        assert f.status != "ok" or f.evidence or f.id == "purity", f.id
    an = results.tool_results["aneuploidy"]
    gained = [r["arm"] for r in bundle.tables["arms"] if r["call"] == "gain"]
    assert gained == an.data["gained_arms"]
    wgd = next(f for f in bundle.findings if f.id == "wgd")
    assert (wgd.margin > 0) == results.tool_results["wgd"].data["wgd"]
    amp = {r["symbol"] for r in bundle.tables["genes"] if r["state"] == "amplification"}
    assert amp == set(results.tool_results["gene_cn"].data["amplified"])
    lost = [r["arm"] for r in bundle.tables["arms"] if r["call"] == "loss"]
    assert lost == an.data["lost_arms"]
    score = next(f for f in bundle.findings if f.id == "aneuploidy_score")
    assert score.value == an.data["score"] == len(gained) + len(lost)
    deep = {r["symbol"] for r in bundle.tables["genes"] if r["state"] == "deep_deletion"}
    assert deep == set(results.tool_results["gene_cn"].data["deep_deleted"])
    _assert_no_mergeable_neighbouring_regions(bundle.tables["regions"], results.build)


def _arm_of(build, chromosome: str, start: int, end: int) -> str | None:  # type: ignore[no-untyped-def]
    """The arm a region lies on, or None when it is on no single Taylor arm."""
    for a in arms(build):
        if a.chromosome == chromosome and a.start <= start and end <= a.end:
            return a.name
    return None


def _assert_no_mergeable_neighbouring_regions(regions, build) -> None:  # type: ignore[no-untyped-def]
    """No two same-type regions on the same chromosome arm lie within region.max_gap of each
    other: such neighbours would have been merged (final review I1)."""
    max_gap = P.PARAMS["region.max_gap"].default
    by_key: dict[tuple[str, str], list[tuple[int, int]]] = {}
    for r in regions:
        arm = _arm_of(build, r["chromosome"], r["start"], r["end"])
        if arm is not None:
            by_key.setdefault((r["type"], arm), []).append((r["start"], r["end"]))
    for (kind, arm), spans in by_key.items():
        spans.sort()
        for (_, end), (start, _) in pairwise(spans):
            assert start - end - 1 > max_gap, (kind, arm, end, start)
