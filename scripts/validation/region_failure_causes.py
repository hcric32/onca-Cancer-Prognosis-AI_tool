"""Why do Onca's focal regions and the ABSOLUTE recount disagree? (analysis only)

Uses the stage-1c run's own cohort/join code, restricted to the doubling-agreeing tumours that
the checks score. Every unmatched region is put in one cause bucket.
Run from the repo root:
    pixi run python scripts/validation/region_failure_causes.py <outdir>
"""

import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, ".")
from onca.compare.regions import Span, match_regions
from onca.independent_reference import active_ir_checks, load_ir_checks
from scripts.validation import _common
from tests.concordance.test_region_reference import (
    AUTOSOMES,
    SEGMENTS,
    build_tables,
)

OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)

checks = [
    c
    for c in active_ir_checks(load_ir_checks())
    if c.id in ("regions_amp_absolute", "regions_del_absolute")
]
counts: dict = {}
cohort, tables = build_tables(checks, counts)
agree = cohort.dropna(subset=["onca_wgd", "absolute_wgd"])
agree = agree[agree["onca_wgd"].astype(bool) == agree["absolute_wgd"].astype(bool)]
print("doubling-agreeing tumours:", len(agree))

summary = _common.ascat_summary()
c2p = _common.case_to_patient(summary)
p2c = pd.Series(c2p.index, index=c2p.to_numpy())
ascat_ploidy = summary.set_index("name")["ploidy"]

# --- segments, both callers, judged tumours only -------------------------------------------
samples = pd.read_csv(_common.data_dir() / "validation" / "absolute_region_samples.tsv", sep="\t")
samples = samples.set_index("patient").loc[agree.index]
abs_seg = pd.read_csv(
    SEGMENTS,
    sep="\t",
    usecols=["Sample", "Chromosome", "Start", "End", "Modal_Total_CN"],
)
abs_seg = abs_seg[abs_seg["Sample"].isin(set(samples["sample"]))]
abs_seg["chromosome"] = abs_seg["Chromosome"].astype(float).astype(int).astype(str)
abs_seg = abs_seg[abs_seg["chromosome"].isin(AUTOSOMES)]
s2p = pd.Series(samples.index, index=samples["sample"].to_numpy())
abs_seg["patient"] = abs_seg["Sample"].map(s2p)
abs_by = {p: g for p, g in abs_seg.groupby("patient")}

raw = _common.raw_dir() / "segments"


def ascat_segments(patient: str) -> pd.DataFrame:
    df = pd.read_csv(raw / f"{p2c[patient]}.segments.txt", sep="\t", dtype={"chr": str})
    df = df[df["chr"].isin(AUTOSOMES)]
    return pd.DataFrame(
        {
            "chromosome": df["chr"],
            "Start": df["startpos"],
            "End": df["endpos"],
            "Modal_Total_CN": df["nMajor"] + df["nMinor"],
        }
    )


def over(seg: pd.DataFrame, s: Span) -> tuple[float, float, float]:
    """(fraction of s covered by segments, max CN, min CN) over s; NaN CN when uncovered."""
    g = seg[(seg["chromosome"] == s.chromosome) & (seg["End"] >= s.start) & (seg["Start"] <= s.end)]
    if g.empty:
        return 0.0, np.nan, np.nan
    lo = np.maximum(g["Start"].to_numpy(), s.start)
    hi = np.minimum(g["End"].to_numpy(), s.end)
    cov = float((hi - lo + 1).clip(min=0).sum()) / s.length
    cn = g["Modal_Total_CN"].to_numpy(float)
    return (
        cov,
        float(np.nanmax(cn)) if np.isfinite(cn).any() else np.nan,
        float(np.nanmin(cn)) if np.isfinite(cn).any() else np.nan,
    )


def bucket(
    kind: str, cov: float, cmax: float, cmin: float, own_cut: float, other_cut: float
) -> str:
    """Cause for a region one caller has and the other does not (no overlap at all).
    own_cut / other_cut: amplification cut-offs (2 x ploidy) of the region's caller / the other."""
    if cov < 0.5:
        return "other caller has no segments over most of it (hole)"
    if kind == "amplification":
        if not np.isfinite(cmax):
            return "other caller CN missing"
        if cmax >= other_cut:
            return "other caller CN reaches its cut (run broken by gap/centromere rule)"
        if cmax >= own_cut:
            return "other CN would pass this caller's cut: ploidy difference"
        r = cmax / other_cut
        return "other CN just below its cut (>=75%)" if r >= 0.75 else "other CN clearly below cut"
    if not np.isfinite(cmin):
        return "other caller CN missing"
    if cmin < 0.5:
        return "other caller CN is 0 (run broken by gap/centromere rule)"
    if cmin < 1.5:
        return "other caller says 1 copy"
    return "other caller says >=2 copies"


rows = []
for check in checks:
    t = check.region_type
    onca_raw = pd.read_csv(
        _common.data_dir() / "validation" / "onca_regions.tsv", sep="\t", dtype={"chromosome": str}
    )
    onca_raw = onca_raw[(onca_raw["type"] == t) & onca_raw["chromosome"].isin(AUTOSOMES)]
    onca_raw["patient"] = onca_raw["case"].map(c2p)
    ref_raw = pd.read_csv(
        _common.data_dir() / "validation" / "absolute_regions.tsv",
        sep="\t",
        dtype={"chromosome": str},
    )
    ref_raw = ref_raw[(ref_raw["type"] == t) & ref_raw["chromosome"].isin(AUTOSOMES)]
    o_by = {p: g for p, g in onca_raw.groupby("patient")}
    r_by = {p: g for p, g in ref_raw.groupby("patient")}
    for i, p in enumerate(agree.index):
        o = [
            Span(f"o{j}", t, r.chromosome, int(r.start), int(r.end))
            for j, r in enumerate(o_by.get(p, pd.DataFrame()).itertuples())
        ]
        r_ = [
            Span(f"a{j}", t, r.chromosome, int(r.start), int(r.end))
            for j, r in enumerate(r_by.get(p, pd.DataFrame()).itertuples())
        ]
        if not o and not r_:
            continue
        a_cut = 2 * float(ascat_ploidy[p2c[p]])
        b_cut = 2 * float(samples.loc[p, "absolute_ploidy"])
        aseg = None
        for m in match_regions(o, r_, 0.5):
            base = {
                "check": check.id,
                "patient": p,
                "cancer_type": agree.loc[p, "cancer_type"],
                "purity": agree.loc[p, "absolute_purity"],
                "verdict": m.verdict,
            }
            if m.verdict in ("shared", "shared_split"):
                for side, spans in (("onca", m.a), ("absolute", m.b)):
                    for s in spans:
                        rows.append({**base, "side": side, "length": s.length, "cause": "matched"})
                continue
            if m.verdict == "partly_overlapping":
                la, lb = sum(s.length for s in m.a), sum(s.length for s in m.b)
                cause = (
                    "partial overlap: Onca side longer"
                    if la > lb
                    else "partial overlap: ABSOLUTE side longer"
                )
                for side, spans in (("onca", m.a), ("absolute", m.b)):
                    for s in spans:
                        rows.append(
                            {
                                **base,
                                "side": side,
                                "length": s.length,
                                "cause": cause,
                                "cover_a": m.cover_a,
                                "cover_b": m.cover_b,
                            }
                        )
                continue
            if m.verdict == "only_a":
                for s in m.a:
                    cov, cmax, cmin = over(abs_by.get(p, abs_seg.iloc[:0]), s)
                    rows.append(
                        {
                            **base,
                            "side": "onca",
                            "length": s.length,
                            "other_cov": cov,
                            "other_max": cmax,
                            "other_min": cmin,
                            "cause": bucket(t, cov, cmax, cmin, a_cut, b_cut),
                        }
                    )
            else:
                if aseg is None:
                    aseg = ascat_segments(p)
                for s in m.b:
                    cov, cmax, cmin = over(aseg, s)
                    rows.append(
                        {
                            **base,
                            "side": "absolute",
                            "length": s.length,
                            "other_cov": cov,
                            "other_max": cmax,
                            "other_min": cmin,
                            "cause": bucket(t, cov, cmax, cmin, b_cut, a_cut),
                        }
                    )
        if i % 1000 == 0:
            print(check.id, i, flush=True)

df = pd.DataFrame(rows)
df.to_csv(OUT / "region_causes.tsv", sep="\t", index=False)

report = {}
for (cid, side), g in df.groupby(["check", "side"]):
    c = Counter(g["cause"])
    report[f"{cid} / {side} regions"] = {k: [v, round(v / len(g), 3)] for k, v in c.most_common()}
for cid, g in df.groupby("check"):
    pr = {}
    for ct, h in g.groupby("cancer_type"):
        on, rf = h[h.side == "onca"], h[h.side == "absolute"]
        if len(on) + len(rf) < 50:
            continue
        P = (on.cause == "matched").mean() if len(on) else np.nan
        R = (rf.cause == "matched").mean() if len(rf) else np.nan
        pr[ct] = {
            "n_onca": len(on),
            "n_abs": len(rf),
            "precision": round(P, 3),
            "recall": round(R, 3),
            "f1": round(2 * P * R / (P + R), 3) if P + R else None,
        }
    report[f"{cid} by cancer type"] = dict(sorted(pr.items(), key=lambda kv: kv[1]["f1"] or 0))
    sz = {}
    g = g.assign(
        size=pd.cut(
            g["length"], [0, 1e5, 1e6, 1e7, 1e9], labels=["<100kb", "100kb-1Mb", "1-10Mb", ">10Mb"]
        )
    )
    for (side, size), h in g.groupby(["side", "size"], observed=True):
        sz[f"{side} {size}"] = [len(h), round((h.cause == "matched").mean(), 3)]
    report[f"{cid} matched share by region size"] = sz
(OUT / "region_causes_summary.json").write_text(json.dumps(report, indent=1))
print(json.dumps(report, indent=1))
