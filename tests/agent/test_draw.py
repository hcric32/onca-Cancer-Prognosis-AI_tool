"""Chat draw: figures for one tumour, written to the session folder and opened (4b)."""

import hashlib
import json
import re
from pathlib import Path
from typing import Any

from onca.agent.model import FakeModel, ToolCall, text_response, tool_response
from tests.agent.support import answer_json
from tests.agent.test_compare_reruns import GAIN_15, compare_session_with_profiles
from tests.agent.test_compare_reruns import rerun as cmp_rerun
from tests.agent.test_reruns import amp6_session, error_of, rerun, setting


def draw(**kw: Any) -> ToolCall:
    base: dict[str, Any] = {
        "figure": "all",
        "tumour": None,
        "run": None,
        "zoom": None,
        "style": None,
    }
    return ToolCall(id="d", name="draw", input={**base, **kw})


def note_of(fake: FakeModel) -> dict[str, Any]:
    result = fake.requests[1].messages[-1]["content"][0]
    assert not result.get("is_error"), result["content"]
    return json.loads(result["content"])  # type: ignore[no-any-return]


def figures_dir(tmp_path: Path) -> Path:
    return tmp_path / "data" / "chat" / "sess" / "figures"


def test_draw_writes_session_folder_and_opens_it(tmp_path: Path) -> None:
    opened: list[Path] = []
    s, fake = amp6_session(
        tmp_path,
        [tool_response([draw(zoom="chr8")]), text_response(answer_json())],
        opener=lambda p: opened.append(p) or True,
    )
    turn = s.ask("Show me chr8")
    folder = figures_dir(tmp_path) / "1"
    assert opened == [folder / "index.html"]
    assert {"fig1.svg", "fig4.svg", "index.html"} <= {p.name for p in folder.iterdir()}
    assert not (tmp_path / "CANARY-RR-1" / "figures").exists()
    assert f"Figure: {folder / 'index.html'}" in turn.files
    note = note_of(fake)
    assert note["figures"] == ["fig1", "fig2", "fig3", "fig4"] and note["zoom"] == "chr8"
    assert str(tmp_path) not in json.dumps(fake.requests[1].messages)


def test_style_is_applied_and_echoed(tmp_path: Path) -> None:
    style = [{"option": "fig.colours.deep_deletion", "value": "#FF0000"}]
    s, fake = amp6_session(
        tmp_path, [tool_response([draw(figure="fig1", style=style)]), text_response(answer_json())]
    )
    s.ask("Make deletions red")
    assert note_of(fake)["options"] == {"fig.colours.deep_deletion": "#ff0000"}
    manifest = json.loads((figures_dir(tmp_path) / "1" / "figures.json").read_text("utf-8"))
    assert manifest["options"]["fig.colours.deep_deletion"] == "#ff0000"


def test_non_option_style_is_refused_with_nearest(tmp_path: Path) -> None:
    style = [{"option": "fig.colours.deletion", "value": "#ff0000"}]
    s, fake = amp6_session(
        tmp_path, [tool_response([draw(style=style)]), text_response(answer_json())]
    )
    s.ask("Make deletions red")
    assert "fig.colours.deep_deletion" in error_of(fake)
    assert not figures_dir(tmp_path).exists()


def test_draw_a_rerun(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])]),
            text_response(answer_json()),
            tool_response([draw(run="x1", figure="fig3")]),
            text_response(answer_json()),
        ],
    )
    s.ask("Re-run")
    s.ask("Draw regions of x1")
    folder = figures_dir(tmp_path) / "1"
    assert {p.name for p in folder.iterdir() if p.suffix == ".svg"} == {"fig3.svg"}
    result = fake.requests[3].messages[-1]["content"][0]
    assert json.loads(result["content"])["run"] == "x1"


def test_fig4_without_zoom_is_refused(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path, [tool_response([draw(figure="fig4")]), text_response(answer_json())]
    )
    s.ask("fig4")
    assert "zoom" in error_of(fake)
    assert not figures_dir(tmp_path).exists()


def test_bad_zoom_text_goes_to_the_model(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path, [tool_response([draw(zoom="chr99")]), text_response(answer_json())]
    )
    s.ask("zoom")
    assert "chr99" in error_of(fake) or "chromosome" in error_of(fake).lower()
    assert not figures_dir(tmp_path).exists()  # a refused draw makes no folder


def test_figure_error_with_a_path_stays_local(tmp_path: Path) -> None:
    s, fake = amp6_session(tmp_path, [tool_response([draw()]), text_response(answer_json())])
    (tmp_path / "CANARY-RR-1" / "evidence" / "findings.json").unlink()
    turn = s.ask("draw")
    content = error_of(fake)
    assert content.startswith("The figure could not be drawn (") and content.endswith(").")
    assert str(tmp_path) not in json.dumps(fake.requests[1].messages)
    assert any(str(tmp_path) in n or "evidence" in n for n in turn.notes)


def test_two_draws_keep_two_folders(tmp_path: Path) -> None:
    calls = [
        ToolCall(id="d1", name="draw", input=draw(figure="fig1").input),
        ToolCall(id="d2", name="draw", input=draw(figure="fig2").input),
    ]
    s, _ = amp6_session(tmp_path, [tool_response(calls), text_response(answer_json())])
    s.ask("two")
    one, two = figures_dir(tmp_path) / "1", figures_dir(tmp_path) / "2"
    assert (one / "fig1.svg").exists() and not (one / "fig2.svg").exists()
    assert (two / "fig2.svg").exists()


def test_browser_failure_still_prints_path(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [tool_response([draw(figure="fig1")]), text_response(answer_json())],
        opener=lambda p: False,
    )
    turn = s.ask("draw")
    folder = figures_dir(tmp_path) / "1"
    assert f"Figure: {folder / 'index.html'}" in turn.files
    assert "Could not open a browser; open the file above yourself." in turn.notes
    assert note_of(fake)["opened"] is False


def _fail_svg(monkeypatch: Any, failing: set[str] | None) -> None:
    import vl_convert as vlc

    real = vlc.vegalite_to_svg
    calls: list[int] = []

    def svg(spec: Any, *a: Any, **k: Any) -> str:
        calls.append(1)
        n = len(calls)
        if failing is None or str(n) in failing:
            raise ValueError("boom /secret/path")
        return str(real(spec, *a, **k))

    monkeypatch.setattr("onca.figures.render.vlc.vegalite_to_svg", svg)


def test_one_failed_export_is_not_reported_as_drawn(tmp_path: Path, monkeypatch: Any) -> None:
    _fail_svg(monkeypatch, {"2"})
    s, fake = amp6_session(tmp_path, [tool_response([draw()]), text_response(answer_json())])
    turn = s.ask("draw")
    assert note_of(fake)["figures"] == ["fig1", "fig3"]
    assert any("fig2.svg" in n and "boom" in n for n in turn.notes)
    assert "secret" not in json.dumps(fake.requests[1].messages)


def test_all_exports_failed_is_refused(tmp_path: Path, monkeypatch: Any) -> None:
    _fail_svg(monkeypatch, None)
    opened: list[Path] = []
    s, fake = amp6_session(
        tmp_path,
        [tool_response([draw()]), text_response(answer_json())],
        opener=lambda p: opened.append(p) or True,
    )
    turn = s.ask("draw")
    assert error_of(fake) == "The figure could not be drawn (export)."
    assert opened == [] and turn.files == []
    assert any("boom" in n for n in turn.notes)
    assert not figures_dir(tmp_path).exists()  # nothing written: no folder left behind


def test_a_bad_option_value_is_refused_not_raised(tmp_path: Path) -> None:
    import pytest

    from onca.agent.draw import DrawRefused, draw_single

    s, _ = amp6_session(tmp_path, [])
    assert s.results_path is not None
    folder = tmp_path / "out"
    with pytest.raises(DrawRefused, match=r"fig\.cn_cap"):
        draw_single(s.results_path, "fig1", None, {"fig.cn_cap": "lots"}, folder)
    assert not folder.exists()


def test_a_chromosome_style_is_accepted(tmp_path: Path) -> None:
    style = [{"option": "fig.chromosomes", "value": "1,2,11"}]
    s, fake = amp6_session(
        tmp_path, [tool_response([draw(figure="fig1", style=style)]), text_response(answer_json())]
    )
    s.ask("Only chromosomes 1, 2 and 11")
    assert note_of(fake)["options"] == {"fig.chromosomes": "1,2,11"}


def _cmp_files(tmp_path: Path) -> dict[str, bytes]:
    cmp = tmp_path / "cmp"
    return {str(p): p.read_bytes() for p in sorted(cmp.rglob("*")) if p.is_file()}


def test_comparison_draw_writes_comparison_figures(tmp_path: Path) -> None:
    s, fake = compare_session_with_profiles(
        tmp_path, [tool_response([draw()]), text_response(answer_json())]
    )
    before = _cmp_files(tmp_path)
    turn = s.ask("Draw the comparison")
    folder = figures_dir(tmp_path) / "1"
    names = {p.name for p in folder.iterdir()}
    assert {"fig1.svg", "fig2.svg", "fig3.svg", "index.html"} <= names
    assert _cmp_files(tmp_path) == before
    note = note_of(fake)
    assert note["tumour"] is None and note["run"] is None
    assert any(line.startswith("Figure: ") for line in turn.files)
    assert str(tmp_path) not in json.dumps(fake.requests[1].messages)


def test_comparison_region_zoom_is_refused(tmp_path: Path) -> None:
    s, fake = compare_session_with_profiles(
        tmp_path, [tool_response([draw(zoom="region:r1")]), text_response(answer_json())]
    )
    s.ask("Zoom on a region")
    assert "cannot zoom on it" in error_of(fake)
    assert not figures_dir(tmp_path).exists()


def test_comparison_chromosome_zoom(tmp_path: Path) -> None:
    s, fake = compare_session_with_profiles(
        tmp_path, [tool_response([draw(zoom="chr8")]), text_response(answer_json())]
    )
    s.ask("chr8")
    assert note_of(fake)["zoom"] == "chr8"


def test_comparison_draw_one_tumour_by_key(tmp_path: Path) -> None:
    s, fake = compare_session_with_profiles(
        tmp_path, [tool_response([draw(tumour="A", figure="fig1")]), text_response(answer_json())]
    )
    s.ask("Draw tumour A")
    assert note_of(fake)["tumour"] == "A"
    folder = figures_dir(tmp_path) / "1"
    assert {p.name for p in folder.iterdir() if p.suffix == ".svg"} == {"fig1.svg"}
    sent = json.dumps(fake.requests[1].messages)
    assert "primary" not in sent and "CANARY" not in sent


def test_comparison_draw_of_a_run(tmp_path: Path) -> None:
    s, fake = compare_session_with_profiles(
        tmp_path,
        [
            tool_response([cmp_rerun(tumour="B", settings=GAIN_15)]),
            text_response(answer_json()),
            tool_response([draw(run="x1", figure="fig2")]),
            text_response(answer_json()),
            tool_response([draw(run="x1", tumour="A")]),
            text_response(answer_json()),
        ],
    )
    s.ask("Re-run B")
    run = s.runs["x1"]
    assert run.comparison is not None
    from onca.compare.output import read_comparison

    for ref in read_comparison(run.comparison).tumours:
        assert hashlib.sha256(Path(ref.results).read_bytes()).hexdigest() == ref.results_sha256
    cmp_before = _cmp_files(tmp_path)
    s.ask("Draw x1")
    folder = figures_dir(tmp_path) / "1"
    assert {p.name for p in folder.iterdir() if p.suffix == ".svg"} == {"fig2.svg"}
    result = json.loads(fake.requests[3].messages[-1]["content"][0]["content"])
    assert result["run"] == "x1"
    assert _cmp_files(tmp_path) == cmp_before
    s.ask("Draw A of x1")
    err = fake.requests[5].messages[-1]["content"][0]
    assert err.get("is_error") and "Tumour A was not re-run in x1." in err["content"]


def test_comparison_fig4_is_the_difference_track(tmp_path: Path) -> None:
    s, fake = compare_session_with_profiles(
        tmp_path, [tool_response([draw(figure="fig4")]), text_response(answer_json())]
    )
    s.ask("difference track")
    assert note_of(fake)["figures"] == ["fig4"]


def test_comparison_fig4_without_a_difference_track_is_refused(tmp_path: Path) -> None:
    s, fake = compare_session_with_profiles(
        tmp_path, [tool_response([draw(figure="fig4")]), text_response(answer_json())]
    )
    table = tmp_path / "cmp" / "tables" / "difference.tsv"  # no rows: no difference track
    table.write_text(table.read_text("utf-8").splitlines()[0] + "\n", encoding="utf-8")
    s.ask("difference track")
    assert error_of(fake) == "This comparison has no difference track (fig4)."
    assert not figures_dir(tmp_path).exists()


def test_comparison_export_failure_is_refused(tmp_path: Path, monkeypatch: Any) -> None:
    _fail_svg(monkeypatch, None)
    opened: list[Path] = []
    s, fake = compare_session_with_profiles(
        tmp_path, [tool_response([draw()]), text_response(answer_json())]
    )
    s.opener = lambda p: opened.append(p) or True
    turn = s.ask("draw")
    assert error_of(fake) == "The figure could not be drawn (export)."
    assert opened == [] and turn.files == []
    assert any("boom" in n for n in turn.notes)
    assert "secret" not in json.dumps(fake.requests[1].messages)
    assert not figures_dir(tmp_path).exists()


def test_comparison_partial_export_lists_only_written_charts(
    tmp_path: Path, monkeypatch: Any
) -> None:
    _fail_svg(monkeypatch, {"2"})
    s, fake = compare_session_with_profiles(
        tmp_path, [tool_response([draw()]), text_response(answer_json())]
    )
    turn = s.ask("draw")
    assert note_of(fake)["figures"] == ["fig1", "fig3", "fig4"]
    assert any("fig2.svg" in n and "boom" in n for n in turn.notes)
    assert not (figures_dir(tmp_path) / "1" / "fig2.svg").exists()
    assert "secret" not in json.dumps(fake.requests[1].messages)


# --- local drawing cards on TurnResult (browser-UI Task 6) ---------------------------------


def test_draw_turn_has_drawing_card_with_spec_paths(tmp_path: Path) -> None:
    style = [{"option": "fig.colours.deep_deletion", "value": "#FF0000"}]
    s, fake = amp6_session(
        tmp_path,
        [tool_response([draw(zoom="chr8", style=style)]), text_response(answer_json())],
    )
    turn = s.ask("Show me chr8")
    assert turn.runs == []
    [card] = turn.drawings
    folder = figures_dir(tmp_path) / "1"
    assert card.folder == folder
    # every figure on the page it links to, not only the four the tool names to the model
    page = (folder / "index.html").read_text(encoding="utf-8")
    assert card.figures == ["fig1", "fig2", "fig3", "fig4", "fig5", "fig6", "fig7", "fig8"]
    assert card.figures == sorted(re.findall(r'<div id="(fig\d)" class="figure">', page))
    assert note_of(fake)["figures"] == ["fig1", "fig2", "fig3", "fig4"]
    assert card.specs == {f: folder / f"{f}.vl.json" for f in card.figures}
    assert all(p.is_file() for p in card.specs.values())
    assert card.run is None and card.zoom == "chr8"
    assert card.options == {"fig.colours.deep_deletion": "#ff0000"}


def test_comparison_draw_card(tmp_path: Path) -> None:
    s, _ = compare_session_with_profiles(
        tmp_path, [tool_response([draw(figure="fig2")]), text_response(answer_json())]
    )
    [card] = s.ask("Draw the arms").drawings
    assert card.figures == ["fig2"] and card.specs["fig2"].is_file()
    assert card.folder == figures_dir(tmp_path) / "1"


def test_cards_never_in_requests(tmp_path: Path) -> None:
    s, fake = amp6_session(
        tmp_path,
        [
            tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])]),
            text_response(answer_json()),
            tool_response([draw(run="x1", figure="fig3")]),
            text_response(answer_json()),
            text_response(answer_json()),
        ],
    )
    first = s.ask("Re-run")
    second = s.ask("Draw regions of x1")
    s.ask("Thanks")
    [run] = first.runs
    [drawing] = second.drawings
    assert drawing.run == "x1"
    local = [str(run.folder), str(drawing.folder), *(str(p) for p in drawing.specs.values())]
    local += [p.name for p in drawing.specs.values()]
    for request in fake.requests:
        body = json.dumps(request.model_dump(mode="json"))
        for text in local:
            assert text not in body
            assert json.dumps(text)[1:-1] not in body
        assert "RunCard" not in body and "DrawingCard" not in body
    for message in s.messages:
        assert "runs" not in message and "drawings" not in message
