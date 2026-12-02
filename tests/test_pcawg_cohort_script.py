"""Tests for the PCAWG open cohort adapter (small in-memory fixtures, no real data)."""

import gzip
import io
import tarfile
from pathlib import Path

import pandas as pd

from scripts.validation.pcawg_cohort import (
    donor_sex,
    iter_segment_members,
    parse_maf,
    segments_to_ascat,
    select_aliquots,
    star_mean,
)


def _inputs() -> dict:
    names = ["a1", "a2", "a3", "a4"]
    purity = pd.DataFrame(
        {
            "samplename": names,
            "purity": [0.8, 0.7, 0.6, 0.5],
            "ploidy": [2.0, 3.1, 2.2, 3.9],
            "wgd_status": ["no_wgd", "wgd", "no_wgd", "wgd"],
            "wgd_uncertain": [False, False, True, False],
        }
    )
    sample_sheet = pd.DataFrame(
        {
            "aliquot_id": [*names, "n1"],
            "icgc_donor_id": ["D1", "D1", "D2", "D2", "D1"],
            "dcc_project_code": ["BRCA-UK", "BRCA-UK", "LIRI-JP", "LIRI-JP", "BRCA-UK"],
            "dcc_specimen_type": [
                "Primary tumour - solid tissue",
                "Primary tumour - solid tissue",
                "Metastatic tumour - NOS",
                "Primary tumour",
                "Normal - blood derived",
            ],
            "library_strategy": ["WGS"] * 5,
        }
    )
    timing = pd.DataFrame({"uuid": ["a1"], "icgc_donor_id": ["D1"], "tissue": ["Breast-AdenoCa"]})
    return {
        "cn_ids": set(names),
        "purity": purity,
        "maf_ids": set(names),
        "sample_sheet": sample_sheet,
        "timing": timing,
        "exclusion": set(),
        "grey": set(),
    }


def test_one_aliquot_per_donor() -> None:
    cohort, drops = select_aliquots(**_inputs())
    assert sorted(cohort["name"]) == ["a1", "a4"]
    assert drops["not_kept_for_donor"] == 2
    c = cohort.set_index("name")
    assert c.loc["a1", "cancer_type"] == "Breast-AdenoCa"  # timing tissue
    assert c.loc["a4", "cancer_type"] == "LIRI-JP"  # sample sheet fallback
    assert c.loc["a4", "donor"] == "D2" and c.loc["a4", "ploidy"] == 3.9


def test_exclusion_list_dropped_grey_list_kept_and_flagged() -> None:
    kw = _inputs() | {"exclusion": {"a1"}, "grey": {"a4"}}
    cohort, drops = select_aliquots(**kw)
    assert "a1" not in set(cohort["name"]) and drops["excluded_list"] == 1
    assert cohort.set_index("name").loc["a4", "grey_listed"] == True  # noqa: E712
    assert sorted(cohort["name"]) == ["a2", "a4"]


def test_exclusion_by_donor_id_drops_all_donor_aliquots() -> None:
    kw = _inputs() | {"exclusion": {"D1"}, "grey": {"D2"}}
    cohort, drops = select_aliquots(**kw)
    assert sorted(cohort["name"]) == ["a4"] and drops["excluded_list"] == 2
    assert bool(cohort["grey_listed"].iloc[0])


def test_missing_cn_purity_snvs_counted() -> None:
    kw = _inputs()
    kw["cn_ids"] = {"a1", "a2", "a3"}  # a4 has purity but no ICGC CN
    kw["purity"] = kw["purity"][kw["purity"]["samplename"] != "a3"]  # a3 has CN but no purity
    kw["maf_ids"] = {"a1"}  # a2 has no SNVs
    cohort, drops = select_aliquots(**kw)
    assert list(cohort["name"]) == ["a1"]
    assert drops["no_cn"] == 1 and drops["no_purity"] == 1 and drops["no_snvs"] == 1
    assert drops["not_kept_for_donor"] == 0


def test_na_segments_dropped_and_counted() -> None:
    seg = pd.DataFrame(
        {
            "chromosome": ["1", "1", "X"],
            "start": [1, 101, 1],
            "end": [100, 200, 50],
            "total_cn": [3, None, 2],
            "major_cn": [2, None, 1],
            "minor_cn": [1, None, 1],
            "star": [3, 1, 2],
        }
    )
    out, n_na = segments_to_ascat(seg, "a1")
    assert n_na == 1
    assert list(out.columns) == ["sample", "chr", "startpos", "endpos", "nMajor", "nMinor"]
    assert out["nMajor"].tolist() == [2, 1] and out["chr"].tolist() == ["1", "X"]
    assert set(out["sample"]) == {"a1"}


def test_star_mean_is_length_weighted() -> None:
    seg = pd.DataFrame({"start": [1, 101], "end": [100, 400], "star": [3, 1]})
    assert abs(star_mean(seg) - (3 * 100 + 1 * 300) / 400) < 1e-9


def test_iter_segment_members_streams_tar(tmp_path: Path) -> None:
    tar_path = tmp_path / "cn.tar.gz"
    body = b"chromosome\tstart\tend\ttotal_cn\tmajor_cn\tminor_cn\tstar\n1\t1\t100\t2\t1\t1\t3\n"
    with tarfile.open(tar_path, "w:gz") as t:
        for name in ["u1", "u2"]:
            info = tarfile.TarInfo(f"{name}.consensus.20170119.somatic.cna.txt")
            info.size = len(body)
            t.addfile(info, io.BytesIO(body))
    got = dict(iter_segment_members(tar_path, keep={"u2"}))
    assert list(got) == ["u2"] and got["u2"]["total_cn"].tolist() == [2]
    assert sorted(n for n, _ in iter_segment_members(tar_path, keep=None)) == ["u1", "u2"]


MAF_HEADER = [
    "Hugo_Symbol",
    "Chromosome",
    "Start_position",
    "Variant_Type",
    "Reference_Allele",
    "Tumor_Seq_Allele2",
    "Tumor_Sample_Barcode",
    "t_alt_count",
    "t_ref_count",
]


def test_parse_maf_filters(tmp_path: Path) -> None:
    rows = [
        ["G1", "1", "100", "SNP", "C", "T", "u1", "5", "20"],  # kept
        ["G2", "1", "200", "DNP", "CC", "TT", "u1", "5", "20"],  # dropped: DNP
        ["G3", "1", "300", "INS", "-", "A", "u1", "5", "20"],  # dropped: INS
        ["G4", "1", "400", "SNP", "C", "T", "u9", "5", "20"],  # dropped: not in keep
        ["G5", "1", "500", "SNP", "C", "T", "u1", "NA", "20"],  # dropped: alt count NA
        ["G6", "1", "600", "SNP", "G", "A", "u1", "3", ""],  # dropped: ref count missing
        ["G7", "chr2", "700", "SNP", "A", "G", "u1", "7", "30"],  # kept, chr normalised
    ]
    path = tmp_path / "x.maf.gz"
    with gzip.open(path, "wt") as f:
        f.write("\t".join(MAF_HEADER) + "\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    df = parse_maf(path, keep={"u1"}, chunksize=2)
    assert len(df) == 2 and set(df["chr"]) == {"1", "2"}
    assert list(df.columns) == [
        "barcode16",
        "chr",
        "pos",
        "ref",
        "alt",
        "t_ref_count",
        "t_alt_count",
    ]
    assert df["pos"].tolist() == [100, 700] and df["t_alt_count"].tolist() == [5, 7]
    assert df["t_ref_count"].tolist() == [20, 30] and set(df["barcode16"].astype(str)) == {"u1"}


def test_donor_sex_maps_and_omits_unknown() -> None:
    clin = pd.DataFrame(
        {"icgc_donor_id": ["D1", "D2", "D3"], "donor_sex": ["female", "male", None]}
    )
    assert donor_sex(clin) == {"D1": "XX", "D2": "XY"}
