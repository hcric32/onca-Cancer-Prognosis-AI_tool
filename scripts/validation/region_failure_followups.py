"""Follow-ups on region_causes.tsv from region_failure_causes.py (analysis only).

pixi run python scripts/validation/region_failure_followups.py <outdir>
"""

import sys

import pandas as pd

sys.path.insert(0, ".")
from scripts.validation import _common

S = sys.argv[1]
df = pd.read_csv(f"{S}/region_causes.tsv", sep="\t")
summary = _common.ascat_summary()
c2p = _common.case_to_patient(summary)
ploidy = pd.Series(
    summary.set_index("name")["ploidy"].loc[c2p.index].to_numpy(), index=c2p.to_numpy()
)
V = _common.data_dir() / "validation"
onca = pd.read_csv(V / "onca_regions.tsv", sep="\t", dtype={"chromosome": str})
onca["patient"] = onca["case"].map(c2p)
samples = pd.read_csv(V / "absolute_region_samples.tsv", sep="\t").set_index("patient")

# 1. Borderline amplification: how far above Onca's own cut is each Onca region's peak?
amp = onca[onca["type"] == "amplification"].copy()
amp["ratio"] = amp["peak_cn"] / (2 * amp["patient"].map(ploidy))
amp["band"] = pd.cut(
    amp["ratio"],
    [0.99, 1.1, 1.25, 1.5, 2, 1e9],
    labels=["1.00-1.10", "1.10-1.25", "1.25-1.5", "1.5-2", ">=2"],
)
o = df[(df.check == "regions_amp_absolute") & (df.side == "onca")]
# Re-attach peak by order is unsafe; join on patient+length instead (lengths are unique enough).
amp["length"] = amp["end"] - amp["start"] + 1
m = o.merge(
    amp[["patient", "length", "ratio", "band", "peak_cn"]], on=["patient", "length"], how="left"
)
print("1. Onca amplified regions: peak CN / Onca's cut (2 x ASCAT ploidy)")
t = m.groupby("band", observed=True).agg(
    n=("cause", "size"),
    matched=("cause", lambda c: (c == "matched").mean()),
    just_below=("cause", lambda c: (c == "other CN just below its cut (>=75%)").mean()),
)
print(t.round(3).to_string())
print("share of all Onca amp regions with peak < 1.25 x cut:", round((m.ratio < 1.25).mean(), 3))
jb = m[m.cause == "other CN just below its cut (>=75%)"]
print("just-below regions: Onca peak CN vs ABSOLUTE max CN (top pairs)")
print(pd.crosstab(jb.peak_cn.clip(upper=12), jb.other_max.clip(upper=12)).iloc[:8, :10].to_string())

# Ploidy: ASCAT vs ABSOLUTE ploidy in the agreeing cohort
pp = pd.DataFrame({"ascat": ploidy, "absolute": samples["absolute_ploidy"]}).dropna()
pp = pp.loc[pp.index.isin(df.patient.unique())]
d = pp.ascat - pp.absolute
print("\nASCAT minus ABSOLUTE ploidy (tumours with regions):", d.describe().round(3).to_dict())

# 2. Tiny regions: per side, share of regions < 100 kb
print("\n2. Regions < 100 kb, share of each side's regions")
for (c, side), g in df.groupby(["check", "side"]):
    tiny = g[g.length < 1e5]
    unmatched = g.cause != "matched"
    tiny_share = ((g.length < 1e5) & unmatched).sum() / unmatched.sum()
    print(
        f"  {c} {side}: {len(tiny)}/{len(g)} = {len(tiny) / len(g):.3f}; "
        f"matched among tiny {(tiny.cause == 'matched').mean():.3f}; "
        f"tiny unmatched as share of all unmatched {tiny_share:.3f}"
    )

# 3. Colorectal deep deletions: where are Onca's unmatched ones?
dl = df[
    (df.check == "regions_del_absolute")
    & (df.side == "onca")
    & df.cancer_type.isin(["READ", "COAD"])
]
dd = onca[(onca["type"] == "deep_deletion")].copy()
dd["length"] = dd["end"] - dd["start"] + 1
x = dl.merge(
    dd[["patient", "length", "chromosome", "start", "end"]], on=["patient", "length"], how="left"
)
x["bin"] = (
    x["chromosome"].astype(str) + ":" + (x["start"] // 1_000_000).astype("Int64").astype(str) + "Mb"
)
print("\n3. READ/COAD Onca deep deletions:", len(x), "unmatched:", (x.cause != "matched").sum())
print(
    x[x.cause != "matched"].groupby("bin").size().sort_values(ascending=False).head(10).to_string()
)
print("causes:", x.cause.value_counts().to_dict())
print(
    "tumours contributing:",
    x.patient.nunique(),
    "; top tumours:",
    x[x.cause != "matched"].patient.value_counts().head(5).to_dict(),
)
print("length quantiles:", x.length.quantile([0.1, 0.5, 0.9]).to_dict())
