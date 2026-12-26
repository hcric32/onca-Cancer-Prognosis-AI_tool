"""Tests for the old-gene-name table script (small made-up HGNC text, no download)."""

from __future__ import annotations

from pathlib import Path

import pytest

from scripts import build_gene_aliases
from scripts.build_gene_aliases import alias_table, read_hgnc, table_text

HGNC = (
    "hgnc_id\tsymbol\tstatus\talias_symbol\tprev_symbol\tlocation\n"
    'HGNC:1\tPRKN\tApproved\t"PDJ|AR-JP|SHARED"\tPARK2\t1q11\n'
    "HGNC:2\tMRE11\tApproved\tTAKEN\tMRE11A\t2q11\n"
    "HGNC:3\tTAKEN\tApproved\t\t\t3q11\n"
    "HGNC:4\tOTHER\tApproved\tSHARED\tUNRELATED\t4q11\n"
    "HGNC:5\tNEWNAME\tApproved\tOLDER\tPANELNAME\t5q11\n"
    "HGNC:7\tFAT1\tApproved\tBOTH\tFAT\t6q11\n"
    "HGNC:8\tCD36\tApproved\tFAT\t\t7q11\n"
    "HGNC:9\tFANCD2\tApproved\t\tFANCD\t8q11\n"
    "HGNC:10\tBRCA2\tApproved\tFANCD\t\t9q11\n"
    "HGNC:11\tMST1\tApproved\t\tD3F15S2\t3p21.31\n"
    "HGNC:12\tAPEH\tApproved\t\tD3F15S2\t3p21.31\n"
    "HGNC:6\tGONE\tEntry Withdrawn\tPDJ\t\t10q11\n"
)


def test_old_names_of_panel_genes_are_listed() -> None:
    table, problems = alias_table(read_hgnc(HGNC), ["PRKN", "MRE11"])
    # TAKEN is another gene's current symbol.
    assert table == {
        "AR-JP": "PRKN",
        "MRE11A": "MRE11",
        "PARK2": "PRKN",
        "PDJ": "PRKN",
        "SHARED": "PRKN",
    }
    assert problems == []


def test_shared_name_is_kept_when_one_owner_is_a_panel_gene() -> None:
    table, _ = alias_table(read_hgnc(HGNC), ["FAT1", "FANCD2", "BRCA2"])
    assert table == {"BOTH": "FAT1", "FAT": "FAT1"}  # FANCD belongs to two panel genes


def test_shared_name_is_dropped_when_the_genes_are_side_by_side() -> None:
    # The position cannot tell which of the two is meant.
    assert alias_table(read_hgnc(HGNC), ["MST1"]) == ({}, [])


def test_renamed_panel_gene_also_maps_from_its_new_symbol() -> None:
    table, problems = alias_table(read_hgnc(HGNC), ["PANELNAME"])
    assert table == {"NEWNAME": "PANELNAME", "OLDER": "PANELNAME"}
    assert len(problems) == 1
    assert "PANELNAME" in problems[0] and "NEWNAME" in problems[0]


def test_panel_gene_hgnc_does_not_know_is_reported() -> None:
    for unknown in ("NOWHERE", "SHARED"):
        table, problems = alias_table(read_hgnc(HGNC), [unknown])
        assert table == {}
        assert len(problems) == 1 and unknown in problems[0]


def test_panel_symbol_is_never_an_old_name_of_another_panel_gene() -> None:
    table, _ = alias_table(read_hgnc(HGNC), ["PRKN", "PDJ"])
    assert "PDJ" not in table


def test_table_text_records_the_source() -> None:
    text = table_text({"PARK2": "PRKN"}, ["a problem"], sha256="abc", downloaded_at="2026-01-01")
    comments = [ln for ln in text.splitlines() if ln.startswith("#")]
    rows = [ln for ln in text.splitlines() if not ln.startswith("#")]
    assert rows == ["previous_symbol\tpanel_symbol", "PARK2\tPRKN"]
    assert "# file dated: 2026-01-01" in comments
    for want in ("hgnc_complete_set.txt", "abc", "2026-01-01", "a problem"):
        assert any(want in c for c in comments)


def test_main_reads_a_local_file_and_needs_force_to_replace(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    source, table = tmp_path / "hgnc.txt", tmp_path / "gene_aliases_v1.tsv"
    source.write_text(HGNC)
    table.write_text("old\n")
    monkeypatch.setattr(build_gene_aliases, "TABLE", table)
    monkeypatch.setattr("sys.argv", ["x", str(source)])
    with pytest.raises(SystemExit, match="--force"):
        build_gene_aliases.main()
    assert table.read_text() == "old\n"
    monkeypatch.setattr("sys.argv", ["x", str(source), "--force"])
    build_gene_aliases.main()
    assert "\nPARK2\tPRKN\n" in table.read_text()
    # The made-up file lacks most panel genes: each one is reported, none dropped in silence.
    assert "TP53 is not a current HGNC symbol" in capsys.readouterr().out
