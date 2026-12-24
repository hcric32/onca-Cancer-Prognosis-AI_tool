"""The library: saved analyses and comparisons found by folder name."""

from __future__ import annotations

import time
from pathlib import Path

import pytest
from fastapi import HTTPException
from fastapi.testclient import TestClient

from onca.compare.output import build_comparison, comparison_tables, write_comparison
from onca.compare.tumourset import load_tumour_set
from onca.results import read_results, write_results
from onca.ui.app import UiSettings
from onca.ui.library import (
    analysis_by_name,
    comparison_by_name,
    list_analyses,
    list_comparisons,
    load_library,
    safe_name,
)
from tests.compare.helpers import analysed

PARAMS = {"compare.region_overlap": 0.5}


def settings(tmp_path: Path) -> UiSettings:
    return UiSettings(data_dir=tmp_path, token="t" * 43, port=8765)


def analysis(tmp_path: Path, name: str, created_at: str) -> Path:
    path = analysed(tmp_path / "analyses", name)
    write_results(read_results(path).model_copy(update={"created_at": created_at}), path)
    return path


def comparison(tmp_path: Path, name: str = "pm") -> tuple[Path, Path, Path]:
    p = analysed(tmp_path / "analyses", "p")
    m = analysed(tmp_path / "analyses", "m")
    ts = load_tumour_set([("p", p), ("m", m)], "p", True)
    cf = build_comparison(ts, PARAMS, created_at="2026-10-20T10:00:00+00:00")
    write_comparison(cf, comparison_tables(cf, ts), tmp_path / "comparisons" / name)
    return tmp_path / "comparisons" / name / "comparison.json", p, m


def test_lists_analyses_newest_first(tmp_path: Path) -> None:
    analysis(tmp_path, "older", "2026-10-01T09:00:00+00:00")
    analysis(tmp_path, "newer", "2026-10-02T09:00:00+00:00")
    entries = list_analyses(settings(tmp_path))
    assert [e.name for e in entries] == ["newer", "older"]
    first = entries[0]
    assert first.created == "2026-10-02"
    assert first.sample_label == "newer" and first.build == "GRCh38"
    assert first.path == tmp_path / "analyses" / "newer" / "results.json"
    assert first.has_evidence is True
    assert analysis_by_name(settings(tmp_path), "older").created == "2026-10-01"


def test_damaged_folder_is_skipped_and_counted(tmp_path: Path) -> None:
    analysis(tmp_path, "good", "2026-10-01T09:00:00+00:00")
    bad = tmp_path / "analyses" / "bad"
    bad.mkdir()
    (bad / "results.json").write_text("{not json")
    (tmp_path / "analyses" / "empty").mkdir()
    library = load_library(settings(tmp_path))
    assert [e.name for e in library.analyses] == ["good"]
    assert library.skipped == 2
    with pytest.raises(HTTPException) as exc:
        analysis_by_name(settings(tmp_path), "bad")
    assert exc.value.status_code == 404


def test_comparison_current_then_stale_when_results_changed(tmp_path: Path) -> None:
    path, p, _ = comparison(tmp_path)
    [entry] = list_comparisons(settings(tmp_path))
    assert entry.stale is None and entry.labels == ["p", "m"] and entry.created == "2026-10-20"
    assert entry.path == path
    write_results(read_results(p).model_copy(update={"created_at": "2027-01-01"}), p)
    entry = comparison_by_name(settings(tmp_path), "pm")
    assert entry.stale is not None and "changed since the comparison was made" in entry.stale


def test_comparison_marked_stale_when_results_changed(tmp_path: Path) -> None:
    _, _, m = comparison(tmp_path)
    m.write_text(m.read_text() + "\n")
    [entry] = list_comparisons(settings(tmp_path))
    assert entry.stale is not None and entry.stale.startswith("m:")


def test_comparison_with_moved_results_is_listed_as_stale(tmp_path: Path) -> None:
    _, _, m = comparison(tmp_path)
    m.unlink()
    [entry] = list_comparisons(settings(tmp_path))
    assert entry.stale is not None and entry.stale.startswith("m: its results file is no longer")


def test_comparison_of_seven_tumours_is_listed(tmp_path: Path) -> None:
    labels = [f"t{i}" for i in range(7)]
    specs = [(x, analysed(tmp_path / "analyses", x)) for x in labels]
    ts = load_tumour_set(specs, None, False)
    cf = build_comparison(ts, PARAMS, created_at="2026-10-20T10:00:00+00:00")
    write_comparison(cf, comparison_tables(cf, ts), tmp_path / "comparisons" / "seven")
    [entry] = list_comparisons(settings(tmp_path))
    assert entry.labels == labels and entry.stale is None
    assert comparison_by_name(settings(tmp_path), "seven").name == "seven"


def test_unreadable_comparison_is_skipped_and_counted(tmp_path: Path) -> None:
    folder = tmp_path / "comparisons" / "bad"
    folder.mkdir(parents=True)
    (folder / "comparison.json").write_text("{nope")
    library = load_library(settings(tmp_path))
    assert library.comparisons == [] and library.skipped == 1


def test_home_page_lists_and_links(ui_client: TestClient, tmp_path: Path) -> None:
    analysis(tmp_path, "tumour-one", "2026-10-02T09:00:00+00:00")
    comparison(tmp_path)
    write_results(
        read_results(tmp_path / "analyses" / "m" / "results.json").model_copy(
            update={"created_at": "2027-01-01"}
        ),
        tmp_path / "analyses" / "m" / "results.json",
    )
    html = ui_client.get("/").text
    for expected in (
        'href="/analysis/tumour-one"',
        'href="/comparison/pm"',
        'href="/analyse"',
        'href="/compare"',
        'href="/audit"',
        "New analysis",
        "New comparison",
        "What was sent",
        "changed since the comparison was made",
        "badge stale",
        "Analyses made with `onca analyse --out` appear here when their folder is inside "
        "ONCA_DATA_DIR/analyses.",
    ):
        assert expected in html


def test_home_page_empty_library(ui_client: TestClient) -> None:
    resp = ui_client.get("/")
    assert resp.status_code == 200 and "No analyses yet." in resp.text


@pytest.mark.parametrize("bad", ["..", ".", "a/b", "a\\b", "", "x" * 121, "a b", "é"])
def test_safe_name_rejects_traversal(bad: str) -> None:
    with pytest.raises(HTTPException) as exc:
        safe_name(bad)
    assert exc.value.status_code == 404


def test_safe_name_accepts_plain_names() -> None:
    for ok in ("a", "tumour-1_x.v2", "x" * 120, "..x"):
        assert safe_name(ok) == ok


def test_home_page_links_to_import_form(ui_client: TestClient) -> None:
    home = ui_client.get("/").text
    assert 'href="/analyse#import"' in home and "Open a results file" in home
    assert 'id="import"' in ui_client.get("/analyse").text


def test_folders_left_out_for_their_name_are_named(ui_client: TestClient, tmp_path: Path) -> None:
    analysis(tmp_path, "good", "2026-10-01T09:00:00+00:00")
    analysis(tmp_path, "My tumour 1", "2026-10-01T09:00:00+00:00")
    analysis(tmp_path, "tumeur <é>", "2026-10-01T09:00:00+00:00")
    (tmp_path / "analyses" / "not an analysis").mkdir()  # no results.json: nothing is missing
    library = load_library(settings(tmp_path))
    assert [e.name for e in library.analyses] == ["good"] and library.skipped == 0
    assert library.bad_names == ["My tumour 1", "tumeur <é>"]
    html = ui_client.get("/").text
    assert (
        "Not listed because of the folder name: My tumour 1, tumeur &lt;é&gt;. Rename the folder "
        "to use only letters (A to Z), digits, dots, hyphens and underscores." in html
    )


@pytest.mark.skipif(not hasattr(time, "tzset"), reason="cannot set the time zone here")
def test_dates_are_the_users_own_day(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # 01:08 on 24 December in Sydney (UTC+11 in summer) is 14:08 on the 23rd in UTC
    analysis(tmp_path, "tumour-20261224T010843", "2026-12-23T14:08:43+00:00")
    analysis(tmp_path, "no-zone", "2026-10-05")
    analysis(tmp_path, "odd", "0001-01-01T00:00:00+14:00")  # must not break the page
    monkeypatch.setenv("TZ", "AEST-10AEDT,M10.1.0,M4.1.0/3")
    time.tzset()
    try:
        made = {e.name: e.created for e in list_analyses(settings(tmp_path))}
        assert made == {"tumour-20261224T010843": "2026-12-24", "no-zone": "2026-10-05"} | {
            "odd": "0001-01-01"
        }
        assert "<td>2026-12-24</td>" in ui_client.get("/").text
        page = ui_client.get("/analysis/tumour-20261224T010843").text
        assert "<dt>Date</dt><dd>2026-12-24</dd>" in page
    finally:
        monkeypatch.undo()
        time.tzset()
