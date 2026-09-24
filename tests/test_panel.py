import pandas as pd

from onca.panel import civic_cn_genes, count_pancan_qualified, recurrence, select_panel


def _gistic() -> tuple[pd.DataFrame, pd.Series]:
    patients = [f"P{i:03d}" for i in range(100)]
    g = pd.DataFrame(0, index=["ERBB2", "CDKN2A", "TP53", "GENEX"], columns=patients, dtype="int8")
    g.loc["ERBB2", patients[:5]] = 2  # 10% of BRCA (first 50), 5% pan-cancer
    g.loc["CDKN2A", patients[60:70]] = -2  # 20% of GBM (last 50), 10% pan-cancer
    g.loc["GENEX", patients[:1]] = 2  # 2% BRCA, 1% pan-cancer (but not an OncoKB gene)
    types = pd.Series(["BRCA"] * 50 + ["GBM"] * 50, index=patients)
    return g, types


def test_recurrence_by_type_and_pancan() -> None:
    g, t = _gistic()
    rec = recurrence(g, t)
    assert rec.loc["ERBB2", "amp_pancan"] == 0.05
    assert rec.loc["ERBB2", "amp_by_type"]["BRCA"] == 0.10
    assert rec.loc["CDKN2A", "del_by_type"]["GBM"] == 0.20


def test_small_types_excluded_from_by_type() -> None:
    g, _ = _gistic()
    t = pd.Series(["BRCA"] * 60 + ["TINY"] * 40, index=g.columns)  # TINY has 40 < 50
    rec = recurrence(g, t)
    assert set(rec.loc["ERBB2", "amp_by_type"]) == {"BRCA"}


def test_civic_cn_genes_ignores_exon_deletions() -> None:
    civic = pd.DataFrame(
        {
            "feature_type": ["Gene"] * 4,
            "gene": ["ERBB2", "EGFR", "PTEN", "CDKN2A"],
            "variant": ["AMPLIFICATION", "EXON 19 DELETION", "LOSS", "Deletion"],
            "variant_id": [1, 2, 3, 4],
        }
    )
    got = civic_cn_genes(civic)
    assert got["ERBB2"]["amp"] == ["1"]
    assert "EGFR" not in got
    assert got["PTEN"]["del"] == ["3"] and got["CDKN2A"]["del"] == ["4"]


def test_select_panel_applies_rule() -> None:
    g, t = _gistic()
    oncokb = pd.DataFrame(
        {
            "Hugo Symbol": ["ERBB2", "CDKN2A", "TP53", "GENEX", "KRAS"],
            "Gene Type": ["ONCOGENE", "TSG", "TSG", "NEITHER", "ONCOGENE"],
        }
    )
    civic = {"KRAS": {"amp": ["9"], "del": []}}
    panel = select_panel(oncokb, recurrence(g, t), civic).set_index("gene")
    assert panel.loc["ERBB2", "role"] == "oncogene"
    assert panel.loc["ERBB2", "inclusion"] == "tcga_recurrence"
    assert panel.loc["ERBB2", "tcga_top_cancer_types"] == "BRCA:0.100"
    assert panel.loc["CDKN2A", "role"] == "tumour_suppressor"
    assert panel.loc["KRAS", "inclusion"] == "civic_evidence"
    assert "TP53" not in panel.index  # no deletions, no CIViC evidence
    assert "GENEX" not in panel.index  # not an OncoKB oncogene/TSG


def test_pancan_count_uses_unrounded_frequencies() -> None:
    rec = pd.DataFrame(
        {
            "amp_pancan": [0.00496, 0.02, 0.0],
            "del_pancan": [0.0, 0.0, 0.006],
            "amp_by_type": [{"BRCA": 0.03}, {"BRCA": 0.05}, {}],
            "del_by_type": [{}, {}, {"GBM": 0.01}],
        },
        index=["NEAR", "HIGH", "TSGX"],
    )
    oncokb = pd.DataFrame(
        {"Hugo Symbol": ["NEAR", "HIGH", "TSGX"], "Gene Type": ["ONCOGENE", "ONCOGENE", "TSG"]}
    )
    panel = select_panel(oncokb, rec, {})
    near = panel.set_index("gene").loc["NEAR", "tcga_pancan_freq"]
    assert near == 0.005  # rounded display value sits exactly at the threshold...
    assert count_pancan_qualified(panel, rec) == 2  # ...but NEAR (0.00496) is not counted
