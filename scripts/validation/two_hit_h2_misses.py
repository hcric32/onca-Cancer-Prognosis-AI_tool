"""Why tumours missed "two hits, likely" in check H2. Exploratory, made after the result was known.

It changes no registered result and prints totals only. For each tumour H2 counted (a breaking TP53
mutation, at most 1,000 PASS mutations, copy number known) it compares ABSOLUTE's copy-number state
with ASCAT's, and estimates the share of TP53 copies that carry the mutation from its read counts.

    python -m scripts.validation.two_hit_h2_misses
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from onca.ingest.formats import load_profile
from onca.models import TumourProfile
from onca.qc import assess_quality
from onca.two_hit import rules
from onca.two_hit.model import GeneTwoHit
from scripts.validation import two_hit_checks as checks

HIGH_SHARE = 0.75  # the same cut as Onca's mutated-copy test


def _tp53(profile: TumourProfile, found: Any) -> GeneTwoHit:
    block = rules.compute_two_hit(profile, found, checks.ASSAY, assess_quality(profile, None))
    return next(g for g in block.genes if g.gene == checks.H2_GENE)


def tumour(job: checks.Job) -> dict[str, Any] | None:
    read = checks.read_tumour(job)
    if isinstance(read, str):
        return None
    gene = _tp53(read.profile, read.found)
    rows = [r for e in gene.events for r in e.rows if r.label == "breaking"]
    if not rows or gene.copy_state == "unknown":
        return None
    ascat = "none"
    if job.ascat_file is not None:
        second = load_profile(job.ascat_file, checks.BUILD, purity=job.ascat_purity)
        ascat = _tp53(second, read.found).copy_state
    best = max(rows, key=lambda r: (r.alt_count or 0) + (r.ref_count or 0))
    depth = (best.alt_count or 0) + (best.ref_count or 0)
    total = gene.segment_cn[0][0]
    share = np.nan
    if depth and total:
        copies = (job.purity * total + 2 * (1 - job.purity)) / (job.purity * total)
        share = (best.alt_count or 0) / depth * copies
    lost = gene.copy_state == "copy_lost"
    return {
        "group": "likely" if gene.answer == "likely" else "LOH, not likely" if lost else "no LOH",
        "ascat": ascat,
        "counted": sum(e.counted for e in gene.events),
        "purity": job.purity,
        "share": share,
    }


def main() -> None:
    ready = checks.prepare(checks.Inputs.standard())
    pairs = [
        (t.cancer_type, j)
        for t, j in zip(ready.tumours, ready.jobs, strict=True)
        if t.cancer_type and t.n_pass <= checks.MAX_PASS_MUTATIONS
    ]
    found = checks.run_all(tumour, [j for _, j in pairs], checks.worker_count(None))
    table = pd.DataFrame(
        [f | {"type": kind} for f, (kind, _) in zip(found, pairs, strict=True) if f is not None]
    )
    print(table.groupby("group")[["purity", "share"]].median().round(2).to_string())
    print(pd.crosstab(table["group"], table["ascat"]).to_string())
    missed = table[table["group"] == "no LOH"]
    lost, many = missed["ascat"] == "copy_lost", missed["counted"] > 1
    high = missed["share"] >= HIGH_SHARE
    print(
        f"no LOH: {len(missed)}; ASCAT has LOH {lost.sum()}; second counted mutation {many.sum()}; "
        f"most copies mutated {high.sum()}; any of these {(lost | many | high).sum()}"
    )
    by_type = missed.assign(ascat_loh=lost).groupby("type")["ascat_loh"].agg(["size", "sum"])
    by_type["mutated"] = table.groupby("type").size()
    print(by_type.sort_values("size", ascending=False).head(6).to_string())


if __name__ == "__main__":
    main()
