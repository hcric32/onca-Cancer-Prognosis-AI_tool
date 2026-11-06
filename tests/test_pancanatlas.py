from pathlib import Path

import numpy as np
import pytest
from openpyxl import Workbook

from onca.annotation import TAYLOR_ARMS
from onca.reference.pancanatlas import (
    is_primary,
    patient_barcode,
    read_absolute,
    read_cbioportal_fga,
    read_gistic_thresholded,
    read_taylor,
    read_thorsson,
)
from onca.reference.sources import PANCANATLAS

ARM_HEADER = [
    "1p",
    "1q",
    "2p",
    "2q",
    "3p",
    "3q",
    "4p",
    "4q",
    "5p",
    "5q",
    "6p",
    "6q",
    "7p",
    "7q",
    "8p",
    "8q",
    "9p",
    "9q",
    "10p",
    "10q",
    "11p",
    "11q",
    "12p",
    "12q",
    "13 (13q)",
    "14 (14q)",
    "15 (15q)",
    "16p",
    "16q",
    "17p",
    "17q",
    "18p",
    "18q",
    "19p",
    "19q",
    "20p",
    "20q",
    "21 (21q)",
    "22 (22q)",
]


def test_barcodes() -> None:
    assert patient_barcode("TCGA-18-3406-01A-01D-1234-01") == "TCGA-18-3406"
    assert is_primary("TCGA-18-3406-01") and not is_primary("TCGA-18-3406-11")


def test_read_taylor_handles_cr_line_endings_and_blanks(tmp_path: Path) -> None:
    header = "\t".join(["Sample", "Type", "Aneuploidy Score", *ARM_HEADER])
    row1 = "\t".join(["TCGA-AA-0001-01", "BRCA", "2", "-1", "", *["0"] * 37])
    row2 = "\t".join(["TCGA-AA-0001-11", "BRCA", "9", *["1"] * 39])  # normal: dropped
    p = tmp_path / "t.txt"
    p.write_text("\r".join([header, row1, row2]) + "\r")
    t = read_taylor(p)
    assert list(t.index) == ["TCGA-AA-0001"]
    assert t.loc["TCGA-AA-0001", "cancer_type"] == "BRCA"
    assert t.loc["TCGA-AA-0001", "aneuploidy_score"] == 2
    assert t.loc["TCGA-AA-0001", "1p"] == -1 and np.isnan(t.loc["TCGA-AA-0001", "1q"])
    assert set(TAYLOR_ARMS) <= set(t.columns)


def test_read_absolute_keeps_called_primaries(tmp_path: Path) -> None:
    p = tmp_path / "a.txt"
    p.write_text(
        "array\tsample\tcall status\tpurity\tploidy\tGenome doublings\n"
        "TCGA-AA-0001-01\tx\tcalled\t0.6\t3.8\t1.0\n"
        "TCGA-AA-0002-01\tx\tlow purity\t0.1\t2.0\t0.0\n"
    )
    a = read_absolute(p)
    assert list(a.index) == ["TCGA-AA-0001"]
    assert a.loc["TCGA-AA-0001", "genome_doublings"] == 1.0


def test_read_gistic_filters_genes_and_primaries(tmp_path: Path) -> None:
    p = tmp_path / "g.tsv"
    p.write_text(
        "Gene Symbol\tLocus ID\tCytoband\tTCGA-AA-0001-01A-11D-X-01\tTCGA-AA-0001-10A-01D-X-01\n"
        "MYC\t4609\t8q24.21\t2\t0\n"
        "GAPDH\t2597\t12p13.31\t0\t0\n"
    )
    g = read_gistic_thresholded(p, genes={"MYC"})
    assert list(g.index) == ["MYC"] and list(g.columns) == ["TCGA-AA-0001"]
    assert int(g.loc["MYC", "TCGA-AA-0001"]) == 2


def _thorsson_xlsx(path: Path, rows: list[tuple[object, object]]) -> Path:
    wb = Workbook()
    ws = wb.active
    assert ws is not None
    ws.title = "PanImmune_MS"
    ws.append(["TCGA Participant Barcode", "Fraction Altered"])
    for r in rows:
        ws.append(list(r))
    wb.save(path)
    return path


def test_read_thorsson_drops_na_and_blank(tmp_path: Path) -> None:
    f = _thorsson_xlsx(
        tmp_path / "t.xlsx",
        [
            ("TCGA-AA-0001", "NA"),
            ("TCGA-AA-0002", ""),
            ("TCGA-AA-0003", 0.3),
            ("TCGA-AA-0004", 0),
            ("TCGA-AA-0005", "abc"),
            ("TCGA-AA-0006", None),
        ],
    )
    s = read_thorsson(f)
    assert s.name == "fraction_altered"
    assert s.to_dict() == {"TCGA-AA-0003": 0.3, "TCGA-AA-0004": 0.0}


def test_read_thorsson_duplicate_barcode_raises(tmp_path: Path) -> None:
    f = _thorsson_xlsx(tmp_path / "t.xlsx", [("TCGA-AA-0001", 0.1), ("TCGA-AA-0001", 0.2)])
    with pytest.raises(ValueError, match="TCGA-AA-0001"):
        read_thorsson(f)


def test_read_cbioportal_fga_primary_first_per_patient(tmp_path: Path) -> None:
    f = tmp_path / "fga.tsv"
    rows = [
        ("sample_id", "study_id", "fraction_genome_altered"),
        ("TCGA-AA-0001-06", "x", "0.9"),
        ("TCGA-AA-0001-01B", "x", "0.2"),
        ("TCGA-AA-0001-01A", "x", "0.1"),
        ("TCGA-AA-0002-01", "x", "0.0"),
    ]
    f.write_text("".join(chr(9).join(r) + chr(10) for r in rows))
    s = read_cbioportal_fga(f)
    assert s.to_dict() == {"TCGA-AA-0001": 0.1, "TCGA-AA-0002": 0.0}
    assert s.index.name == "patient"


def test_pancanatlas_sources_include_absolute_segments() -> None:
    assert any(s.key == "absolute_segments" for s in PANCANATLAS)
