"""Tests for GDC open MAF listing and untimed-tumour selection (canned hits, no network)."""

import gzip
import json
from pathlib import Path

import httpx
import pandas as pd
import pytest

from scripts.validation import gdc_snvs
from scripts.validation.gdc_snvs import (
    MafPick,
    analyte,
    build_snv_parquet,
    fetch_maf_listing,
    lift_to_hg19,
    parse_maf,
    select_mafs,
    untimed_targets,
)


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


def test_select_non_target_non_primary_counts_as_not_target():
    hits = [_hit("f1", "TCGA-ZZ-0001", "TCGA-ZZ-0001-06A-01D-0001-01", "Metastatic")]
    picks, drops = select_mafs(hits, {"TCGA-AA-0001-01A"})
    assert picks == [] and drops["not_target"] == 1 and drops["not_primary"] == 0


def test_select_hit_with_two_tumour_aliquots_expands():
    h = _hit("f1", "TCGA-AA-0001", "TCGA-AA-0001-01A-01D-0001-01")
    extra = {
        "submitter_id": "TCGA-AA-0002-01A",
        "sample_type": "Primary Tumor",
        "portions": [
            {"analytes": [{"aliquots": [{"submitter_id": "TCGA-AA-0002-01A-01D-0001-01"}]}]}
        ],
    }
    h["cases"][0]["samples"].append(extra)
    picks, _ = select_mafs([h], {"TCGA-AA-0001-01A", "TCGA-AA-0002-01A"})
    assert [p.barcode16 for p in picks] == ["TCGA-AA-0001-01A", "TCGA-AA-0002-01A"]


def test_fetch_listing_filter_and_truncation_guard():
    seen = {}

    def handler(request: httpx.Request) -> httpx.Response:
        seen["filters"] = request.url.params["filters"]
        return httpx.Response(
            200, json={"data": {"hits": [{"file_id": "a"}], "pagination": {"total": 1}}}
        )

    client = httpx.Client(transport=httpx.MockTransport(handler))
    assert fetch_maf_listing(client) == [{"file_id": "a"}]
    assert '"open"' in seen["filters"] and "Masked Somatic Mutation" in seen["filters"]

    def truncated(request: httpx.Request) -> httpx.Response:
        return httpx.Response(
            200, json={"data": {"hits": [{"file_id": "a"}], "pagination": {"total": 5}}}
        )

    with pytest.raises(RuntimeError, match="truncated"):
        fetch_maf_listing(httpx.Client(transport=httpx.MockTransport(truncated)))


_COLS = [
    "Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2", "Variant_Type",
    "FILTER", "t_ref_count", "t_alt_count", "callers",
]  # fmt: skip


def _write_maf(path: Path, rows: list[list[str]], cols: list[str] = _COLS) -> Path:
    lines = ["#version gdc-1.0.0", "\t".join(cols)] + ["\t".join(r) for r in rows]
    with gzip.open(path, "wt") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


_ROWS = [
    ["chr1", "100", "A", "G", "SNP", "PASS", "20", "10", "mutect2;varscan2;muse"],
    ["chr1", "200", "A", "G", "SNP", "PASS", "20", "10", "mutect2"],
    ["chr1", "300", "A", "G", "SNP", "panel_of_normals", "20", "10", "mutect2;muse"],
    ["chr1", "400", "AC", "GT", "DNP", "PASS", "20", "10", "mutect2;muse"],
    ["chr1", "500", "A", "G", "SNP", "PASS", "20", "", "mutect2;muse"],
]


def test_parse_maf_applies_snv_rule(tmp_path):
    p = _write_maf(tmp_path / "a.maf.gz", _ROWS)
    out = parse_maf(p)
    assert len(out) == 1
    assert list(out.columns) == ["chr", "pos", "ref", "alt", "t_ref_count", "t_alt_count"]
    assert out["pos"].tolist() == [100]


def test_parse_maf_strips_chr_prefix(tmp_path):
    p = _write_maf(tmp_path / "a.maf.gz", _ROWS)
    assert parse_maf(p)["chr"].tolist() == ["1"]


def test_parse_maf_missing_callers_column_raises(tmp_path):
    cols = [c for c in _COLS if c != "callers"]
    rows = [r[:-1] for r in _ROWS]
    p = _write_maf(tmp_path / "a.maf.gz", rows, cols)
    with pytest.raises(ValueError, match="missing columns: callers"):
        parse_maf(p)


class FakeLifter:
    """Mimics pyliftover: 0-based in, list of (chrom, pos0, strand, score) out."""

    def __init__(self, table):
        self.table = table

    def convert_coordinate(self, chrom, pos0):
        return self.table.get((chrom, pos0))


def test_lift_drops_unmapped_other_chrom_and_minus_strand():
    snv = pd.DataFrame(
        {
            "chr": ["1", "1", "1", "1", "1"],
            "pos": [100, 200, 300, 400, 500],
            "ref": ["A"] * 5,
            "alt": ["G"] * 5,
            "t_ref_count": [1] * 5,
            "t_alt_count": [1] * 5,
        }
    )
    lifter = FakeLifter(
        {
            ("chr1", 99): [("chr1", 1099, "+", 1)],
            ("chr1", 199): [],
            ("chr1", 299): [("chr2", 5, "+", 1)],
            ("chr1", 399): [("chr1", 7, "-", 1)],
            ("chr1", 499): None,
        }
    )
    out, drops = lift_to_hg19(snv, lifter)
    assert drops == {"unmapped": 2, "other_chromosome": 1, "minus_strand": 1}
    assert out["pos"].tolist() == [1100]
    assert out["chr"].tolist() == ["1"]


def _pick(code, file_id):
    aliquot = code + "-01D-0001-01"
    return MafPick(code[:12], code, aliquot, file_id, f"{file_id}.maf.gz", "TCGA-BRCA")


def test_build_parquet_keeps_most_snv_maf_per_tumour(tmp_path):
    good = ["chr1", "{p}", "A", "G", "SNP", "PASS", "20", "10", "mutect2;muse"]
    maf_dir = tmp_path / "mafs"
    maf_dir.mkdir()
    _write_maf(maf_dir / "f1.maf.gz", [[*good[:1], "100", *good[2:]]])
    _write_maf(maf_dir / "f2.maf.gz", [[*good[:1], str(100 + i), *good[2:]] for i in range(3)])
    _write_maf(maf_dir / "f3.maf.gz", [[*good[:1], "100", *good[2:]]])
    picks = [_pick("TCGA-AA-0001-01A", "f1"), _pick("TCGA-AA-0001-01A", "f2"),
             _pick("TCGA-AA-0002-01A", "f3")]  # fmt: skip
    lifter = FakeLifter({("chr1", p): [("chr1", p + 10, "+", 1)] for p in range(99, 110)})
    chain = tmp_path / "chain.gz"
    chain.write_bytes(b"x")
    out = tmp_path / "o" / "snvs.parquet"
    meta = build_snv_parquet(picks, maf_dir, out, lifter, chain_path=chain, select_drops={"a": 1})
    df = pd.read_parquet(out)
    assert list(df.columns) == [
        "barcode16", "chr", "pos", "ref", "alt", "t_ref_count", "t_alt_count"
    ]  # fmt: skip
    assert df.groupby("barcode16").size().to_dict() == {
        "TCGA-AA-0001-01A": 3,
        "TCGA-AA-0002-01A": 1,
    }
    side = json.loads(out.with_suffix(".meta.json").read_text())
    assert side["tumours"]["TCGA-AA-0001-01A"]["file_id"] == "f2"
    assert side["tumours"]["TCGA-AA-0001-01A"]["n_snv_hg19"] == 3
    assert side["select_drops"] == {"a": 1} and len(side["chain_sha256"]) == 64
    assert meta["n_tumours"] == 2
