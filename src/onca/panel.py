"""Database-derived copy-number gene panel selection (M1a+ spec §3). Pure functions."""

from __future__ import annotations

import pandas as pd

PER_TYPE_MIN_FREQ = 0.02
PANCAN_MIN_FREQ = 0.005
MIN_TYPE_SIZE = 50
CIVIC_AMP = frozenset({"AMPLIFICATION"})
CIVIC_DEL = frozenset(
    {"DELETION", "LOSS", "COPY NUMBER LOSS", "HOMOZYGOUS DELETION", "DEEP DELETION"}
)
AMP_TYPES = frozenset({"ONCOGENE", "ONCOGENE_AND_TSG"})
DEL_TYPES = frozenset({"TSG", "ONCOGENE_AND_TSG"})
PANEL_COLUMNS = (
    "gene",
    "role",
    "inclusion",
    "tcga_pancan_freq",
    "tcga_top_cancer_types",
    "civic_ids",
)


def recurrence(gistic: pd.DataFrame, cancer_type: pd.Series) -> pd.DataFrame:
    """Per-gene GISTIC +2 / -2 frequencies, pan-cancer and per type (types >= MIN_TYPE_SIZE)."""
    patients = [p for p in gistic.columns if p in cancer_type.index]
    g = gistic[patients]
    types = cancer_type.loc[patients]
    sizes = types.value_counts()
    big = [str(t) for t, n in sizes.items() if n >= MIN_TYPE_SIZE]
    amp, dele = (g == 2), (g == -2)
    out = pd.DataFrame(index=g.index)
    out["amp_pancan"] = amp.mean(axis=1)
    out["del_pancan"] = dele.mean(axis=1)
    amp_by = {t: amp.loc[:, (types == t).to_numpy()].mean(axis=1) for t in big}
    del_by = {t: dele.loc[:, (types == t).to_numpy()].mean(axis=1) for t in big}
    out["amp_by_type"] = pd.Series(
        [{t: float(amp_by[t][gene]) for t in big} for gene in g.index], index=g.index, dtype=object
    )
    out["del_by_type"] = pd.Series(
        [{t: float(del_by[t][gene]) for t in big} for gene in g.index], index=g.index, dtype=object
    )
    return out


def civic_cn_genes(civic: pd.DataFrame) -> dict[str, dict[str, list[str]]]:
    """Gene -> {"amp": [variant_ids], "del": [variant_ids]} for CIViC copy-number variants."""
    out: dict[str, dict[str, list[str]]] = {}
    rows = civic[civic["feature_type"] == "Gene"]
    for gene, variant, vid in zip(rows["gene"], rows["variant"], rows["variant_id"], strict=True):
        v = str(variant).strip().upper()
        kind = "amp" if v in CIVIC_AMP else "del" if v in CIVIC_DEL else None
        if kind is None:
            continue
        out.setdefault(str(gene), {"amp": [], "del": []})[kind].append(str(vid))
    return out


def _top(by_type: dict[str, float]) -> str:
    hits = sorted(
        ((t, f) for t, f in by_type.items() if f >= PER_TYPE_MIN_FREQ), key=lambda x: -x[1]
    )
    return ";".join(f"{t}:{f:.3f}" for t, f in hits)


def select_panel(
    oncokb: pd.DataFrame, rec: pd.DataFrame, civic: dict[str, dict[str, list[str]]]
) -> pd.DataFrame:
    """Apply the spec §3 inclusion rule to the OncoKB gene list."""
    rows = []
    for gene, gtype in zip(oncokb["Hugo Symbol"], oncokb["Gene Type"], strict=True):
        ev = civic.get(gene, {"amp": [], "del": []})
        has = gene in rec.index
        amp_p = float(rec.loc[gene, "amp_pancan"]) if has else 0.0
        del_p = float(rec.loc[gene, "del_pancan"]) if has else 0.0
        amp_t: dict[str, float] = rec.loc[gene, "amp_by_type"] if has else {}
        del_t: dict[str, float] = rec.loc[gene, "del_by_type"] if has else {}
        amp_rec = amp_p >= PANCAN_MIN_FREQ or any(f >= PER_TYPE_MIN_FREQ for f in amp_t.values())
        del_rec = del_p >= PANCAN_MIN_FREQ or any(f >= PER_TYPE_MIN_FREQ for f in del_t.values())
        amp_ok = gtype in AMP_TYPES and (amp_rec or bool(ev["amp"]))
        del_ok = gtype in DEL_TYPES and (del_rec or bool(ev["del"]))
        if not (amp_ok or del_ok):
            continue
        is_amp = amp_ok and (not del_ok or amp_p >= del_p)
        recur, civ = (amp_rec, ev["amp"]) if is_amp else (del_rec, ev["del"])
        inclusion = "both" if recur and civ else "tcga_recurrence" if recur else "civic_evidence"
        rows.append(
            {
                "gene": gene,
                "role": "oncogene" if is_amp else "tumour_suppressor",
                "inclusion": inclusion,
                "tcga_pancan_freq": round(amp_p if is_amp else del_p, 4),
                "tcga_top_cancer_types": _top(amp_t if is_amp else del_t),
                "civic_ids": ",".join(civ),
            }
        )
    return (
        pd.DataFrame(rows, columns=list(PANEL_COLUMNS)).sort_values("gene").reset_index(drop=True)
    )


def count_pancan_qualified(panel: pd.DataFrame, rec: pd.DataFrame) -> int:
    """Recurrence-included panel genes whose UNROUNDED pan-cancer frequency, in the chosen
    direction, meets PANCAN_MIN_FREQ (the TSV's tcga_pancan_freq is rounded to 4 dp)."""
    n = 0
    for gene, role, inclusion in zip(panel["gene"], panel["role"], panel["inclusion"], strict=True):
        if inclusion == "civic_evidence" or gene not in rec.index:
            continue
        col = "amp_pancan" if role == "oncogene" else "del_pancan"
        n += float(rec.loc[gene, col]) >= PANCAN_MIN_FREQ
    return n
