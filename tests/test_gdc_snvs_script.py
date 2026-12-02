"""Tests for GDC open MAF listing and untimed-tumour selection (canned hits, no network)."""

import pandas as pd

from scripts.validation import gdc_snvs
from scripts.validation.gdc_snvs import analyte, select_mafs, untimed_targets


def _hit(file_id: str, case: str, aliquot: str, sample_type: str = "Primary Tumor") -> dict:
    normal = case + "-10A-01D-0001-01"
    return {
        "file_id": file_id,
        "file_name": f"{file_id}.maf.gz",
        "cases": [
            {
                "submitter_id": case,
                "project": {"project_id": "TCGA-BRCA"},
                "samples": [
                    {
                        "submitter_id": aliquot[:16],
                        "sample_type": sample_type,
                        "portions": [{"analytes": [{"aliquots": [{"submitter_id": aliquot}]}]}],
                    },
                    {
                        "submitter_id": case + "-10A",
                        "sample_type": "Blood Derived Normal",
                        "portions": [{"analytes": [{"aliquots": [{"submitter_id": normal}]}]}],
                    },
                ],
            }
        ],
    }


def test_analyte_letter():
    assert analyte("TCGA-04-1331-01A-01D-0431-01") == "D"
    assert analyte("TCGA-04-1331-01A-01W-0421-08") == "W"
    assert analyte("TCGA-04") == ""


def test_select_mafs_drops_amplified_and_non_primary():
    hits = [
        _hit("f1", "TCGA-AA-0001", "TCGA-AA-0001-01A-01D-0001-01"),
        _hit("f2", "TCGA-AA-0002", "TCGA-AA-0002-01A-01W-0001-01"),
        _hit("f3", "TCGA-AA-0003", "TCGA-AA-0003-01A-01X-0001-01"),
        _hit("f4", "TCGA-AA-0004", "TCGA-AA-0004-06A-01D-0001-01", "Metastatic"),
        _hit("f5", "TCGA-ZZ-0009", "TCGA-ZZ-0009-01A-01D-0001-01"),
    ]
    targets = {"TCGA-AA-0001-01A", "TCGA-AA-0002-01A", "TCGA-AA-0003-01A", "TCGA-AA-0004-06A"}
    picks, drops = select_mafs(hits, targets)
    assert [p.barcode16 for p in picks] == ["TCGA-AA-0001-01A"]
    assert picks[0].file_id == "f1" and picks[0].project == "TCGA-BRCA"
    assert drops == {
        "not_target": 1,
        "not_primary": 1,
        "amplified_dna": 2,
        "other_analyte": 0,
        "duplicate": 0,
    }


def test_select_other_analyte_counted():
    hits = [_hit("f1", "TCGA-AA-0001", "TCGA-AA-0001-01A-01R-0001-01")]
    picks, drops = select_mafs(hits, {"TCGA-AA-0001-01A"})
    assert picks == [] and drops["other_analyte"] == 1


def test_select_one_maf_per_tumour():
    hits = [
        _hit("f2", "TCGA-AA-0001", "TCGA-AA-0001-01A-01D-0001-01"),
        _hit("f1", "TCGA-AA-0001", "TCGA-AA-0001-01A-01D-0002-01"),
    ]
    picks, drops = select_mafs(hits, {"TCGA-AA-0001-01A"})
    assert [p.file_id for p in picks] == ["f1"]
    assert drops["duplicate"] == 1


def test_untimed_targets_excludes_tumours_with_mc3_snvs():
    names = ["TCGA-AA-0001", "TCGA-AA-0002", "TCGA-AA-0003", "TCGA-AA-0004", "TCGA-AA-0005"]
    summary = pd.DataFrame(
        {
            "name": names,
            "barcodeTumour": [f"{n}-01A-11D-0001-01" for n in names],
            "QC": ["Pass"] * 5,
            "purity": [0.8] * 5,
            "ploidy": [3.0] * 5,
            "cancer_type": ["BRCA", "BRCA", "LUAD", "LUAD", "LUAD"],
        }
    )
    labels = pd.DataFrame(
        {
            "case": names,
            "cancer_type": ["BRCA", "BRCA", "LUAD", "LUAD", "LUAD"],
            "wgd": ["True", "True", "True", "False", "True"],
            "qc_verdict": ["pass"] * 5,
            "ploidy": [3.0] * 5,
            "excluded": [None, None, None, None, "low purity"],
        }
    )
    mc3 = pd.DataFrame({"barcode16": ["TCGA-AA-0001-01A"] * 3})
    out = untimed_targets(labels, summary, mc3)
    assert list(out.columns) == ["case", "barcode16", "cancer_type"]
    assert out["case"].tolist() == ["TCGA-AA-0002", "TCGA-AA-0003"]
    assert out["barcode16"].tolist() == ["TCGA-AA-0002-01A", "TCGA-AA-0003-01A"]


def test_constants():
    assert gdc_snvs.KEEP_ANALYTE == "D"
    assert frozenset("WGX") == gdc_snvs.AMPLIFIED_ANALYTES
