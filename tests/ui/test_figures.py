"""Interactive figures in the page: chart specs, zoom, style options, export."""

from __future__ import annotations

import asyncio
import hashlib
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from onca.compare.output import build_comparison, write_comparison
from onca.compare.output import comparison_tables as tables_of
from onca.compare.tumourset import load_tumour_set
from onca.figures.compare_charts import build_comparison_charts
from onca.figures.compare_data import comparison_tables, load_comparison_input
from onca.figures.data import figure_tables, load_figure_input
from onca.figures.options import OPTIONS, resolve_options
from onca.figures.render import build_charts
from onca.ui import routes_compare, routes_figures
from tests.compare.helpers import analysed
from tests.figures.test_compare_data import no_amp


def make(tmp_path: Path, name: str = "t1") -> Path:
    return analysed(tmp_path / "analyses", name)


def make_comparison(tmp_path: Path, name: str = "c1") -> Path:
    paths = [
        ("p", analysed(tmp_path / "analyses", "p")),
        ("m", analysed(tmp_path / "analyses", "m", no_amp())),  # type: ignore[arg-type]
    ]
    ts = load_tumour_set(paths, "p", True)
    cf = build_comparison(ts, {"compare.region_overlap": 0.5})
    return write_comparison(cf, tables_of(cf, ts), tmp_path / "comparisons" / name)


def digests(folder: Path) -> dict[str, str]:
    return {
        p.relative_to(folder).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(folder.rglob("*"))
        if p.is_file()
    }


def plot_specs(path: Path, overrides: dict[str, object]) -> dict[str, dict]:  # type: ignore[type-arg]
    opts = resolve_options({}, overrides)
    charts = build_charts(figure_tables(load_figure_input(path), opts), opts)
    return {n: c.to_dict() for n, c in charts.items()}


def test_specs_equal_plot_specs(ui_client: TestClient, tmp_path: Path) -> None:
    path = make(tmp_path)
    expected = plot_specs(path, {})
    resp = ui_client.get("/analysis/t1/charts")
    assert resp.status_code == 200
    assert resp.json() == {"specs": expected}
    assert set(expected) == {"fig1", "fig2", "fig3", "fig5", "fig6", "fig7", "fig8"}


def test_set_option_changes_specs(ui_client: TestClient, tmp_path: Path) -> None:
    path = make(tmp_path)
    resp = ui_client.get("/analysis/t1/charts", params=[("set", "fig.cn_cap=6")])
    assert resp.json() == {"specs": plot_specs(path, {"fig.cn_cap": "6"})}


def test_zoom_adds_fig4(ui_client: TestClient, tmp_path: Path) -> None:
    make(tmp_path)
    resp = ui_client.get("/analysis/t1/charts", params={"zoom": "chr11"})
    assert resp.status_code == 200
    assert set(resp.json()["specs"]) == {
        "fig1",
        "fig2",
        "fig3",
        "fig4",
        "fig5",
        "fig6",
        "fig7",
        "fig8",
    }


def test_bad_option_400_with_problems(ui_client: TestClient, tmp_path: Path) -> None:
    make(tmp_path)
    resp = ui_client.get("/analysis/t1/charts", params=[("set", "fig.cn_cap=500")])
    assert resp.status_code == 400
    problems = resp.json()["problems"]
    assert problems and any("fig.cn_cap" in p for p in problems)


def test_bad_zoom_400_with_figure_error_text(ui_client: TestClient, tmp_path: Path) -> None:
    make(tmp_path)
    resp = ui_client.get("/analysis/t1/charts", params={"zoom": "region:nope"})
    assert resp.status_code == 400
    assert any("No region called nope" in p for p in resp.json()["problems"])


def test_unknown_analysis_is_404(ui_client: TestClient) -> None:
    assert ui_client.get("/analysis/nope/charts").status_code == 404
    assert ui_client.get("/analysis/..%2Fx/charts").status_code == 404


def test_chart_page_csp_allows_eval_only_there(ui_client: TestClient, tmp_path: Path) -> None:
    make(tmp_path)
    csp = ui_client.get("/analysis/t1").headers["content-security-policy"]
    assert "'unsafe-eval'" in csp
    home = ui_client.get("/").headers["content-security-policy"]
    assert "'unsafe-eval'" not in home


def test_analysis_page_has_figure_controls(ui_client: TestClient, tmp_path: Path) -> None:
    make(tmp_path)
    body = ui_client.get("/analysis/t1").text
    assert "/static-vega/vega.js" in body and "/static/figures.js" in body
    assert 'id="figure-tabs"' in body and 'id="zoom-picker"' in body
    assert "<iframe" not in body
    assert "region:" in body  # region ids from the analysis are in the zoom picker


def test_vega_bundle_served_with_auth(ui_client: TestClient, anon_client: TestClient) -> None:
    assert anon_client.get("/static-vega/vega.js").status_code == 403
    resp = ui_client.get("/static-vega/vega.js")
    assert resp.status_code == 200
    assert resp.headers["content-type"].startswith("text/javascript")
    assert "vegaEmbed" in resp.text
    assert ui_client.get("/static-vega/vega.js").text == resp.text


def test_figure_options_listing(ui_client: TestClient) -> None:
    rows = ui_client.get("/figure-options").json()
    assert [r["key"] for r in rows] == list(OPTIONS)
    cap = next(r for r in rows if r["key"] == "fig.cn_cap")
    assert cap["default"] == 8.0 and cap["allowed"] == "2 to 50"
    assert cap["meaning"] == OPTIONS["fig.cn_cap"].meaning


def test_export_writes_only_under_ui_figures_and_saved_folder_untouched(
    ui_client: TestClient, tmp_path: Path
) -> None:
    path = make(tmp_path)
    before = digests(path.parent)
    top_before = digests(tmp_path / "analyses")
    resp = ui_client.post(
        "/analysis/t1/export", data={"zoom": "chr11", "formats": ["svg"], "set": ["fig.cn_cap=6"]}
    )
    assert resp.status_code == 200, resp.text
    body = resp.json()
    assert body["failed"] == []
    names = {f["name"] for f in body["files"]}
    assert {"fig1.svg", "fig4.svg", "index.html", "figures.json"} <= names
    assert not any(n.endswith((".png", ".pdf")) for n in names)
    assert digests(path.parent) == before
    assert digests(tmp_path / "analyses") == top_before
    folders = list((tmp_path / "ui" / "figures").iterdir())
    assert len(folders) == 1 and len(folders[0].name) == 32
    for f in body["files"]:
        got = ui_client.get(f["url"])
        assert got.status_code == 200
        assert got.content == (folders[0] / f["name"]).read_bytes()
        assert "attachment" in got.headers["content-disposition"]


def test_export_bad_input_400(ui_client: TestClient, tmp_path: Path) -> None:
    make(tmp_path)
    r = ui_client.post("/analysis/t1/export", data={"formats": ["gif"]})
    assert r.status_code == 400 and r.json()["problems"]
    r = ui_client.post("/analysis/t1/export", data={"set": ["fig.cn_cap=500"], "formats": ["svg"]})
    assert r.status_code == 400
    assert not (tmp_path / "ui" / "figures").exists()


def test_export_requires_post_header(ui_client: TestClient, tmp_path: Path) -> None:
    make(tmp_path)
    r = ui_client.post("/analysis/t1/export", data={"formats": ["svg"]}, headers={"X-Onca": "0"})
    assert r.status_code == 403


def test_export_file_route_rejects_traversal(ui_client: TestClient, tmp_path: Path) -> None:
    make(tmp_path)
    (tmp_path / "secret.txt").write_text("secret", encoding="utf-8")
    first = ui_client.post("/analysis/t1/export", data={"formats": ["svg"]}).json()["files"][0]
    hexid = first["url"].split("/")[2]
    for url in (
        f"/export/{hexid}/..%2F..%2F..%2Fsecret.txt",
        f"/export/{hexid}/..",
        "/export/..%2F..%2Fanalyses/results.json",
        "/export/..%2Fui/figures.json",
        f"/export/{hexid}/missing.svg",
        "/export/ABC/index.html",
    ):
        resp = ui_client.get(url)
        assert resp.status_code == 404 and b"secret" not in resp.content, url


def test_comparison_specs_equal_plot_specs(ui_client: TestClient, tmp_path: Path) -> None:
    path = make_comparison(tmp_path)
    opts = resolve_options({}, {})
    t = comparison_tables(load_comparison_input(path, opts), opts)
    expected = {n: c.to_dict() for n, c in build_comparison_charts(t, opts).items()}
    resp = ui_client.get("/comparison/c1/charts")
    assert resp.status_code == 200
    assert resp.json() == {"specs": expected}
    assert "fig4" in expected  # the pair has a difference track


def test_comparison_zoom_overrides_chromosomes(ui_client: TestClient, tmp_path: Path) -> None:
    path = make_comparison(tmp_path)
    opts = resolve_options({}, {"fig.chromosomes": "11"})
    t = comparison_tables(load_comparison_input(path, opts), opts)
    expected = {n: c.to_dict() for n, c in build_comparison_charts(t, opts).items()}
    resp = ui_client.get("/comparison/c1/charts", params={"zoom": "chr11"})
    assert resp.json() == {"specs": expected}
    bad = ui_client.get("/comparison/c1/charts", params={"zoom": "region:x"})
    assert bad.status_code == 400 and "belongs to one tumour" in bad.json()["problems"][0]


def test_comparison_export(ui_client: TestClient, tmp_path: Path) -> None:
    path = make_comparison(tmp_path)
    before = digests(path.parent)
    resp = ui_client.post("/comparison/c1/export", data={"formats": ["svg"]})
    assert resp.status_code == 200, resp.text
    assert "fig1.svg" in {f["name"] for f in resp.json()["files"]}
    assert digests(path.parent) == before


def on_event_loop() -> bool:
    try:
        asyncio.get_running_loop()
    except RuntimeError:
        return False
    return True


def test_slow_work_runs_off_the_event_loop(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Work done on the event loop holds up every other request until it ends."""
    make_comparison(tmp_path)
    seen: dict[str, bool] = {}

    def spy(module: object, name: str) -> None:
        real = getattr(module, name)

        def wrapped(*args: object, **kwargs: object) -> object:
            seen[name] = on_event_loop()
            return real(*args, **kwargs)

        monkeypatch.setattr(module, name, wrapped)

    spy(routes_figures, "write_figures")
    spy(routes_figures, "write_comparison_figures")
    spy(routes_compare, "load_tumour_set")
    assert ui_client.post("/analysis/p/export", data={}).status_code == 200
    assert ui_client.post("/comparison/c1/export", data={}).status_code == 200
    form = {"pick": ["p", "m"], "label:p": "P", "label:m": "M"}
    assert ui_client.post("/compare", data=form).status_code == 200
    assert seen == {
        "write_figures": False,
        "write_comparison_figures": False,
        "load_tumour_set": False,
    }
