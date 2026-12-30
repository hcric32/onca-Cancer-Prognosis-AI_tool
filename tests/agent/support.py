"""Shared builders for agent tests. Synthetic data only."""

from __future__ import annotations

import json
from collections.abc import Iterable
from typing import Any

import pandas as pd

from onca.analysis import run_analysis
from onca.evidence.model import EvidenceBundle
from onca.reference.manifest import ReferenceManifest
from onca.reference.store import ReferenceStore
from onca.results import AnalysisResults
from onca.tools.registry import default_tools
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend


def small_store() -> ReferenceStore:
    rows = [
        {"case": f"{ct}{i}", "cancer_type": ct, "feature": f, "value": v}
        for ct in ("BRCA", "OV")
        for i, v in enumerate([0.1, 0.2, 2.5, 3.5])
        for f in ("ploidy.ploidy", "cin_signatures.CX1")
    ]
    manifest = ReferenceManifest(
        cohort="test", version="1", onca_version="0", built_at="x", sources={}, n_cases=8
    )
    return ReferenceStore(pd.DataFrame(rows), manifest)


def make_results(
    label: str = "synthetic", with_reference: bool = True, cancer_type: str | None = "BRCA"
) -> AnalysisResults:
    profile = busy_profile().model_copy(update={"sample_label": label})
    return run_analysis(
        profile,
        default_tools(FakeBackend()),
        cancer_type=cancer_type,
        reference=small_store() if with_reference else None,
    )


def claim(
    text: str,
    citations: list[str],
    section: str = "summary",
    kind: str = "observation",
) -> dict[str, Any]:
    return {"section": section, "kind": kind, "text": text, "citations": citations}


def draft_json(*claims: dict[str, Any]) -> str:
    return json.dumps({"claims": list(claims)})


def answer_json(*claims: dict[str, Any]) -> str:
    return json.dumps({"claims": [{k: v for k, v in c.items() if k != "section"} for c in claims]})


def make_results_and_bundle(
    label: str = "synthetic", with_reference: bool = True, cancer_type: str | None = "BRCA"
) -> tuple[AnalysisResults, EvidenceBundle]:
    """make_results with its evidence bundle (no sensitivity runs, for speed)."""
    from onca.evidence.build import run_analysis_with_evidence

    profile = busy_profile().model_copy(update={"sample_label": label})
    results, bundle = run_analysis_with_evidence(
        profile,
        default_tools(FakeBackend()),
        cancer_type=cancer_type,
        reference=small_store() if with_reference else None,
        sensitivity=False,
    )
    assert bundle is not None
    return results, bundle


def weak_ids(entries: Iterable[str], ids: Iterable[str]) -> list[str]:
    """The ids that some `weak` entries stand for: an entry with * is every gene of ``ids`` but
    those named after it."""
    known = list(ids)
    out: list[str] = []
    for entry in entries:
        shared, _, others = entry.partition(" except ")
        before, star, after = shared.partition("*")
        if not star:
            out.append(entry)
            continue
        named = {f"{before}{g}{after}" for g in others.split(", ")}
        out += [
            i
            for i in known
            if i.startswith(before)
            and i.endswith(after)
            and not set(i[len(before) : len(i) - len(after)]) & {".", ":"}
            and i not in named
        ]
    return out
