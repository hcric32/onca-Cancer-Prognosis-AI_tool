"""Evidence for the 12 pre-registered eval tumours (needs ~/onca-data; marked reference)."""

import pandas as pd
import pytest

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
