import csv
import json
from pathlib import Path

import pytest

from onca.compare.output import (
    RELATED_TEXT,
    TABLE_COLUMNS,
    UNRELATED_TEXT,
    build_comparison,
    comparison_tables,
    made_by_onca_compare,
    read_comparison,
    summary_text,
    write_comparison,
)
from onca.compare.tumourset import CompareError, TumourSet, load_tumour_set
from tests.compare.helpers import analysed

PARAMS = {"compare.region_overlap": 0.5}


def two(tmp_path: Path, related: bool = True, baseline: str | None = "p") -> TumourSet:
    return load_tumour_set(
        [("p", analysed(tmp_path, "p")), ("m", analysed(tmp_path, "m"))], baseline, related
    )


def test_file_records_tumours_checksums_and_relationship(tmp_path: Path) -> None:
    ts = two(tmp_path)
    cf = build_comparison(ts, PARAMS, created_at="2026-10-14T00:00:00+00:00")
    assert cf.kind == "onca-comparison" and cf.baseline == "p" and cf.related is True
    assert (
        cf.relationship == RELATED_TEXT and "declared related by the user" in RELATED_TEXT.lower()
    )
    assert [t.label for t in cf.tumours] == ["p", "m"]
    assert cf.tumours[0].results_sha256 == ts.tumours[0].sha256
    assert Path(cf.tumours[0].results).is_absolute()
    assert cf.params == PARAMS and len(cf.pairs) == 1
    assert build_comparison(two(tmp_path, related=False), PARAMS).relationship == UNRELATED_TEXT


def test_tables_have_every_documented_column(tmp_path: Path) -> None:
    ts = two(tmp_path)
    tables = comparison_tables(build_comparison(ts, PARAMS), ts)
    assert set(tables) == set(TABLE_COLUMNS) == {"arms", "genes", "regions", "values", "difference"}
    for name, rows in tables.items():
        assert rows, name
        assert all(list(r) == list(TABLE_COLUMNS[name]) for r in rows), name
    assert len(tables["regions"]) == 2


def test_write_and_read_round_trip(tmp_path: Path) -> None:
    ts = two(tmp_path)
    cf = build_comparison(ts, PARAMS)
    path = write_comparison(cf, comparison_tables(cf, ts), tmp_path / "cmp")
    assert path == tmp_path / "cmp" / "comparison.json"
    assert read_comparison(path) == cf
    assert made_by_onca_compare(tmp_path / "cmp")
    with (tmp_path / "cmp" / "tables" / "arms.tsv").open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert rows[0]["arm"] == "1p" and rows[0]["verdict"] == "shared"
    columns = json.loads((tmp_path / "cmp" / "tables" / "columns.json").read_text("utf-8"))
    assert columns == TABLE_COLUMNS


def test_rewriting_replaces_its_own_folder_only(tmp_path: Path) -> None:
    ts = two(tmp_path)
    cf = build_comparison(ts, PARAMS)
    tables = comparison_tables(cf, ts)
    write_comparison(cf, tables, tmp_path / "cmp")
    write_comparison(cf, tables, tmp_path / "cmp")  # its own folder: replaced
    mine = tmp_path / "mine"
    mine.mkdir()
    (mine / "thesis.docx").write_text("x", encoding="utf-8")
    with pytest.raises(CompareError, match="was not made by onca compare"):
        write_comparison(cf, tables, mine)
    assert (mine / "thesis.docx").exists()
    with pytest.raises(CompareError, match="inside"):
        write_comparison(cf, tables, ts.tumours[0].results_path.parent)


def test_out_given_as_dot_from_inside_a_comparison_is_replaced(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    ts = two(tmp_path)
    cf = build_comparison(ts, PARAMS)
    tables = comparison_tables(cf, ts)
    write_comparison(cf, tables, tmp_path / "cmp")
    monkeypatch.chdir(tmp_path / "cmp")
    path = write_comparison(cf, tables, Path("."))
    assert path == (tmp_path / "cmp" / "comparison.json").resolve()
    assert read_comparison(path) == cf


def test_a_set_file_inside_out_is_refused(tmp_path: Path) -> None:
    ts = two(tmp_path)
    cf = build_comparison(ts, PARAMS)
    tables = comparison_tables(cf, ts)
    write_comparison(cf, tables, tmp_path / "cmp")
    toml = tmp_path / "cmp" / "set.toml"
    toml.write_text("x", encoding="utf-8")
    with pytest.raises(CompareError, match=r"set\.toml"):
        write_comparison(cf, tables, tmp_path / "cmp", set_file=toml)
    assert toml.exists()


def test_summary_puts_caveats_first_and_counts_events(tmp_path: Path) -> None:
    text = summary_text(build_comparison(two(tmp_path), PARAMS))
    lines = text.splitlines()
    assert lines[0] == "Comparison of p (baseline) and m"
    assert RELATED_TEXT in lines[1]
    assert text.index("segmented separately") < text.index("Regions")
    assert "acquired" not in text.lower()
    regions_line = next(x for x in lines if x.startswith("Regions:"))
    assert "shared" in regions_line and "only in" not in regions_line
    assert "CCND1" in text  # altered genes are listed
    assert "Ploidy" in text and "difference" in text


def test_unreadable_comparison_is_plain(tmp_path: Path) -> None:
    p = tmp_path / "comparison.json"
    p.write_text("{", encoding="utf-8")
    with pytest.raises(CompareError, match="onca compare"):
        read_comparison(p)
