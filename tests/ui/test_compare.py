"""New comparison, the comparison page and the comparison chat (browser-UI Task 8).
Synthetic tumours, fake model."""

from __future__ import annotations

import html
import json
import re
import shutil
from pathlib import Path
from typing import Any

import pytest
from fastapi.testclient import TestClient

from onca.agent.model import FakeModel, text_response, tool_response
from onca.compare.output import read_comparison, status_words
from onca.compare.tumourset import LABEL_RULE
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from onca.results import write_results
from onca.tools.registry import default_tools
from onca.ui import chat as chat_mod
from onca.ui.app import UiSettings
from onca.ui.chat import NAMES_NOT_SCREENED, NO_KEY
from onca.ui.client_names import NAME_NOT_SAVED, save_client_names
from onca.ui.library import AnalysisEntry
from onca.ui.routes_compare import unique_labels
from onca.validation_wording import label_words
from tests.agent.support import answer_json, claim
from tests.agent.test_compare_reruns import GAIN_15, rerun
from tests.agent.test_draw import draw
from tests.compare.helpers import base_specs
from tests.helpers import make_profile
from tests.test_cin_signatures import FakeBackend
from tests.test_cli import write_segments
from tests.ui.test_chat import _digest, _no_browser, poll

NAME_A = "canary-cmp-a-20261023T101010"
NAME_B = "canary-cmp-b-20261023T101011"
LABEL_A = "CANARY-CMP-A"
LABEL_B = "CANARY-CMP-B"


@pytest.fixture(autouse=True)
def _api_key(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("ANTHROPIC_API_KEY", "test-key-not-real")


def make_pair(tmp_path: Path, *, store_inputs: bool = True) -> tuple[Path, Path]:
    """Two analyses (B has the 8q gain) in ONCA_DATA_DIR/analyses, from real segments files."""
    specs = base_specs()
    gained = [s for s in specs if s[0] != "8"] + [("8", 1, 145_138_636, 3.0, 2.0, 1.0)]
    out: list[Path] = []
    for name, label, rows in ((NAME_A, LABEL_A, specs), (NAME_B, LABEL_B, gained)):
        src = tmp_path / "src"
        src.mkdir(exist_ok=True)
        seg = write_segments(src / f"{label}.tsv", make_profile(rows, label=label))
        profile = load_profile(seg, GenomeBuild.GRCH38)
        results, bundle = run_analysis_with_evidence(profile, default_tools(FakeBackend()))
        folder = tmp_path / "analyses" / name
        folder.mkdir(parents=True)
        write_results(results, folder / "results.json")
        write_bundle(bundle, folder, folder / "results.json")
        if store_inputs:
            inputs = tmp_path / "ui" / "inputs" / name
            inputs.mkdir(parents=True)
            shutil.copy2(seg, inputs / seg.name)
        # As the analysis page leaves it: every file name saved for screening.
        settings = UiSettings(data_dir=tmp_path, token="t", port=1)
        save_client_names(settings, name, files=[seg.name], all_known=True)
        out.append(folder / "results.json")
    return out[0], out[1]


def compare_form(picks: list[str] | None = None, **extra: Any) -> dict[str, Any]:
    picks = [NAME_A, NAME_B] if picks is None else picks
    data: dict[str, Any] = {"pick": picks, f"label:{NAME_A}": LABEL_A, f"label:{NAME_B}": LABEL_B}
    data.update(extra)
    return data


def make_comparison(client: TestClient, **extra: Any) -> str:
    r = client.post("/compare", data=compare_form(**extra))
    assert r.status_code == 200, r.text
    done = poll(client, r.json()["job"], {"done", "failed"})
    assert done["state"] == "done", done
    redirect = str(done["redirect"])
    assert redirect.startswith("/comparison/")
    return redirect.removeprefix("/comparison/")


def entry(label: str) -> AnalysisEntry:
    return AnalysisEntry(label, Path(label), label, None, "GRCh38", "0", "2026-10-23", True)


def test_unique_labels_for_same_sample() -> None:
    assert unique_labels([entry("S"), entry("T"), entry("S"), entry("S")]) == [
        "S",
        "T",
        "S-2",
        "S-3",
    ]
    # A suffixed label never collides with a real sample label either.
    assert unique_labels([entry("S"), entry("S-2"), entry("S")]) == ["S", "S-2", "S-3"]


def test_form_lists_analyses_with_prefilled_labels(ui_client: TestClient, tmp_path: Path) -> None:
    make_pair(tmp_path)
    page = ui_client.get("/compare").text
    assert f'name="label:{NAME_A}" value="{LABEL_A}"' in page
    assert 'name="related"' in page and 'id="baseline"' in page
    assert 'data-param="compare.region_overlap"' in page and "0.1 to 1" in page


def test_invalid_label_shows_rule_message(ui_client: TestClient, tmp_path: Path) -> None:
    make_pair(tmp_path)
    r = ui_client.post("/compare", data=compare_form(**{f"label:{NAME_A}": "-bad"}))
    assert r.status_code == 400
    assert LABEL_RULE in r.json()["error"]
    assert not (tmp_path / "comparisons").exists()


def test_pick_count_enforced(ui_client: TestClient, tmp_path: Path) -> None:
    make_pair(tmp_path)
    for picks in ([], [NAME_A], [NAME_A, NAME_B] * 4):
        r = ui_client.post("/compare", data=compare_form(picks))
        assert r.status_code == 400
        assert r.json()["error"] == "Pick between 2 and 6 analyses."
    assert not (tmp_path / "comparisons").exists()


def test_new_comparison_writes_folder_and_redirects(ui_client: TestClient, tmp_path: Path) -> None:
    make_pair(tmp_path)
    name = make_comparison(ui_client, baseline=LABEL_A, related="true")
    folder = tmp_path / "comparisons" / name
    assert name.startswith("canary-cmp-a-canary-cmp-b-2026") or name.startswith("canary-cmp-a-")
    assert (folder / "comparison.json").is_file() and (folder / "tables" / "genes.tsv").is_file()
    cf = read_comparison(folder / "comparison.json")
    assert cf.baseline == LABEL_A and cf.related is True
    assert [t.label for t in cf.tumours] == [LABEL_A, LABEL_B]
    assert ui_client.get(f"/comparison/{name}").status_code == 200
    # Not related, no baseline, one parameter changed.
    plain = make_comparison(ui_client, set="compare.region_overlap=0.6")
    cf2 = read_comparison(tmp_path / "comparisons" / plain / "comparison.json")
    assert cf2.baseline is None and cf2.related is False
    assert cf2.params["compare.region_overlap"] == 0.6


def test_compare_param_out_of_range_refused(ui_client: TestClient, tmp_path: Path) -> None:
    make_pair(tmp_path)
    r = ui_client.post("/compare", data=compare_form(set="compare.region_overlap=5"))
    assert r.status_code == 400
    assert "compare.region_overlap must be between 0.1 and 1" in r.json()["error"]
    bad = ui_client.post("/compare", data=compare_form(set="compare.nope=1"))
    assert bad.status_code == 400 and "unknown comparison parameter" in bad.json()["error"]
    assert not (tmp_path / "comparisons").exists()


def test_comparison_page_shows_keys_and_verdicts(ui_client: TestClient, tmp_path: Path) -> None:
    make_pair(tmp_path)
    name = make_comparison(ui_client, baseline=LABEL_A)
    page = ui_client.get(f"/comparison/{name}").text
    assert "<dt>Tumour A</dt><dd>" + LABEL_A in page
    assert "<dt>Tumour B</dt><dd>" + LABEL_B in page
    assert "Tumours: A = CANARY-CMP-A, B = CANARY-CMP-B. In questions, call them tumour A" in page
    cf = read_comparison(tmp_path / "comparisons" / name / "comparison.json")
    [pair] = cf.pairs
    shown = [c for c in pair.comparisons if c.event]
    assert shown
    words = {
        "only_in": "only in",
        "shared_split": "shared, split differently",
        "partly_overlapping": "partly overlapping",
        "not_comparable": "not comparable",
        "not_assessed": "not assessed",
    }
    for c in shown:
        word = words.get(c.verdict, c.verdict) + (f" {c.only_in}" if c.only_in else "")
        row = (
            f"<td>{c.title}</td><td>{word}</td><td>{c.confidence or ''}</td>"
            f"<td>{status_words(c)}</td><td>{c.a.display}</td><td>{c.b.display}</td>"
        )
        assert row in page.replace("&#39;", "'").replace("&amp;", "&"), row
    assert any(c.verdict == "only_in" for c in shown)  # the planted 8q gain
    # The status of every call is in its row, and the rows left out are not called "no event".
    assert '<th scope="col">Labels</th>' in page
    assert {label_words("aneuploidy"), label_words("gene_cn.gain_loss")} <= {
        status_words(c) for c in shown
    }
    assert "no copy-number gain or loss in either tumour are not listed" in page
    assert "Copy-neutral LOH is not compared by arm or gene." in page
    assert 'id="chat-form"' in page and 'data-base="/comparison/' in page
    assert f'<p class="pair-quality">{html.escape(pair.quality)}</p>' in page
    assert ui_client.get(f"/comparison/{name}/charts").status_code == 200
    assert ui_client.get("/comparison/nope").status_code == 404


def test_stale_comparison_banner_and_chat_disabled(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_a, _ = make_pair(tmp_path)
    name = make_comparison(ui_client)
    results_a.write_text(results_a.read_text(encoding="utf-8") + "\n", encoding="utf-8")
    made: list[int] = []
    monkeypatch.setattr(chat_mod, "make_adapter", lambda: made.append(1))
    page = ui_client.get(f"/comparison/{name}").text
    assert 'id="stale-banner"' in page and LABEL_A in page.split('id="stale-banner"')[1][:300]
    assert 'id="chat-form"' not in page and 'id="chat-blocked"' in page
    assert 'id="figure-banner"' in page  # figures say why they are not drawn
    # Chat drawings still need the chart library when the page's own figures fail.
    assert "/static-vega/vega.js" in page and "/static/figures.js" not in page
    r = ui_client.post("/chat/open", data={"kind": "comparison", "name": name})
    assert r.status_code == 400 and "changed since the comparison was made" in r.json()["error"]
    assert made == []


def test_no_api_key_message(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_pair(tmp_path)
    name = make_comparison(ui_client)
    monkeypatch.delenv("ANTHROPIC_API_KEY")
    r = ui_client.post("/chat/open", data={"kind": "comparison", "name": name})
    assert r.status_code == 400 and r.json()["error"] == NO_KEY
    assert NO_KEY in ui_client.get(f"/comparison/{name}").text


def open_cmp_chat(
    client: TestClient, monkeypatch: pytest.MonkeyPatch, name: str, fake: FakeModel
) -> tuple[str, dict[str, Any]]:
    monkeypatch.setattr(chat_mod, "make_adapter", lambda: fake)
    r = client.post("/chat/open", data={"kind": "comparison", "name": name})
    assert r.status_code == 200, r.text
    body: dict[str, Any] = r.json()
    handle = client.app.state.chats.get(body["chat"])  # type: ignore[attr-defined]
    handle.session.tools_factory = lambda: default_tools(FakeBackend())
    return str(body["chat"]), body


def turn(client: TestClient, chat: str, text: str) -> dict[str, Any]:
    r = client.post(f"/chat/{chat}/ask", data={"text": text})
    assert r.status_code == 200, r.text
    done = poll(client, r.json()["job"], {"done", "failed"})
    assert done["state"] == "done", done
    result: dict[str, Any] = done["result"]
    return result


def test_comparison_chat_letter_keys_only(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_pair(tmp_path)
    cmp_name = make_comparison(
        ui_client, baseline="left", **{f"label:{NAME_A}": "left", f"label:{NAME_B}": "right"}
    )
    answer = text_response(answer_json(claim("{t.A} and {t.B}.", ["r1"])))
    fake = FakeModel([answer, answer])
    chat, body = open_cmp_chat(ui_client, monkeypatch, cmp_name, fake)
    assert body["key_line"] == (
        "Tumours: A = left, B = right. In questions, call them tumour A, tumour B."
    )
    assert body["notes"] == []  # both inputs are stored: re-runs on for both
    view = turn(ui_client, chat, "What does tumour A have that tumour B lacks?")
    assert view["claims"] == ["left and right."]  # letters filled locally
    blocked = turn(ui_client, chat, "Is the Left one gained?")
    problem = blocked["problem"]
    assert blocked["notes"] == [] and problem and "a tumour label" in problem
    assert "tumour A, tumour B" in problem and "left" not in problem
    assert len(fake.requests) == 1
    blob = json.dumps([q.model_dump(mode="json") for q in fake.requests])
    for secret in ("left", "right", LABEL_A, LABEL_B, NAME_A, NAME_B, cmp_name, chat):
        assert secret not in blob, secret


def test_missing_input_turns_reruns_off_for_that_tumour(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_pair(tmp_path)
    shutil.rmtree(tmp_path / "ui" / "inputs" / NAME_B)
    name = make_comparison(ui_client)
    _, body = open_cmp_chat(ui_client, monkeypatch, name, FakeModel([]))
    assert body["notes"] == [
        f"{LABEL_B}: re-runs are off - attach this tumour's segments file below to enable them."
    ]
    # Attaching B's own file turns them on; a wrong file is refused with the reason.
    src = next((tmp_path / "ui" / "inputs" / NAME_A).iterdir())
    wrong = ui_client.post(
        f"/comparison/{name}/input/{LABEL_B}", files={"file": ("a.tsv", src.read_bytes())}
    )
    assert wrong.status_code == 400 and "checksum differs" in wrong.json()["error"]
    assert (
        ui_client.post(
            f"/comparison/{name}/input/nobody", files={"file": ("a.tsv", b"1")}
        ).status_code
        == 404
    )
    seg_b = tmp_path / "src" / f"{LABEL_B}.tsv"
    ok = ui_client.post(
        f"/comparison/{name}/input/{LABEL_B}", files={"file": ("../b.tsv", seg_b.read_bytes())}
    )
    assert ok.status_code == 200, ok.text
    stored = list((tmp_path / "ui" / "inputs" / NAME_B).iterdir())
    assert [p.name for p in stored] == ["b.tsv"]
    assert list((tmp_path / "ui" / "uploads").iterdir()) == []  # uploads removed after use
    _, again = open_cmp_chat(ui_client, monkeypatch, name, FakeModel([]))
    assert again["notes"] == []


def test_comparison_chat_says_when_a_file_name_is_not_known(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_pair(tmp_path)
    name = make_comparison(ui_client)
    folder = tmp_path / "ui" / "input_names"
    (folder / f"{NAME_B}.json").write_text("")  # damaged
    _, body = open_cmp_chat(ui_client, monkeypatch, name, FakeModel([]))
    assert body["notes"] == [NAMES_NOT_SCREENED]

    def disk_full(*a: object, **k: object) -> None:
        raise OSError("No space left on device")

    monkeypatch.setattr("onca.ui.client_names.write_files", disk_full)
    seg_a = (tmp_path / "src" / f"{LABEL_A}.tsv").read_bytes()
    resp = ui_client.post(
        f"/comparison/{name}/input/{LABEL_A}", files={"file": ("Roe Ann.tsv", seg_a)}
    )
    assert resp.status_code == 200 and resp.json() == {"ok": True, "note": NAME_NOT_SAVED}
    assert (tmp_path / "ui" / "inputs" / NAME_A / "Roe_Ann.tsv").read_bytes() == seg_a


def test_comparison_no_touch(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_a, results_b = make_pair(tmp_path)
    name = make_comparison(ui_client)
    cmp_folder = tmp_path / "comparisons" / name
    folders = [cmp_folder, results_a.parent, results_b.parent]
    before = [_digest(f) for f in folders]
    _no_browser(monkeypatch)
    done = text_response(answer_json())
    fake = FakeModel(
        [
            tool_response([rerun(tumour="all", settings=GAIN_15)]),
            done,
            tool_response([draw(zoom="chr8")]),
            done,
        ]
    )
    chat, _ = open_cmp_chat(ui_client, monkeypatch, name, fake)
    first = turn(ui_client, chat, "What if the gain offset were 1.5?")
    assert first["runs"], first["notes"]
    second = turn(ui_client, chat, "Show chromosome 8")
    assert second["drawings"], second
    spec = ui_client.get(second["drawings"][0]["urls"][second["drawings"][0]["figures"][0]])
    assert spec.status_code == 200
    exported = ui_client.post(f"/comparison/{name}/export", data={"formats": ["svg"]})
    assert exported.status_code == 200, exported.text
    assert [_digest(f) for f in folders] == before


def test_prefilled_duplicate_labels_never_leave(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Two analyses with one sample label: the form's own S / S-2 go through the gate."""
    specs = base_specs()
    names = ("s-20261023T101010", "s-20261023T101011")
    for name in names:
        src = tmp_path / "src" / name
        src.mkdir(parents=True)
        seg = write_segments(src / "S.tsv", make_profile(specs, label="S"))
        profile = load_profile(seg, GenomeBuild.GRCH38)
        results, bundle = run_analysis_with_evidence(profile, default_tools(FakeBackend()))
        folder = tmp_path / "analyses" / name
        folder.mkdir(parents=True)
        write_results(results, folder / "results.json")
        write_bundle(bundle, folder, folder / "results.json")
    page = ui_client.get("/compare").text
    prefilled = re.findall(r'name="label:([^"]+)" value="([^"]*)"', page)
    assert sorted(v for _, v in prefilled) == ["S", "S-2"]
    data: dict[str, Any] = {"pick": [n for n, _ in prefilled]}
    data.update({f"label:{n}": v for n, v in prefilled})
    r = ui_client.post("/compare", data=data)
    done = poll(ui_client, r.json()["job"], {"done", "failed"})
    assert done["state"] == "done", done
    cmp_name = str(done["redirect"]).removeprefix("/comparison/")
    answer = text_response(answer_json(claim("{t.A} and {t.B}.", ["r1"])))
    fake = FakeModel([answer, answer])
    chat, _ = open_cmp_chat(ui_client, monkeypatch, cmp_name, fake)
    turn(ui_client, chat, "What does tumour A have that tumour B lacks?")
    for typed in ("Tell me about S-2", "tell me about s-2"):
        view = turn(ui_client, chat, typed)
        problem = view["problem"]
        assert "a tumour label" in problem and "tumour A, tumour B" in problem
    assert len(fake.requests) == 1
    blob = json.dumps([q.model_dump(mode="json") for q in fake.requests])
    for secret in ("S-2", "s-2", *names, cmp_name, chat):
        assert secret not in blob, secret


def test_input_folders_never_collide(tmp_path: Path, ui_client: TestClient) -> None:
    from onca.ui.app import UiSettings
    from onca.ui.chat import tumour_input_name

    settings = UiSettings(data_dir=tmp_path, token="x", port=1)
    elsewhere = str(tmp_path / "elsewhere" / "results.json")
    long = "x" * 100
    names = {
        tumour_input_name(settings, long + "1", elsewhere, "a b"),
        tumour_input_name(settings, long + "2", elsewhere, "a b"),
        tumour_input_name(settings, "c", elsewhere, "a b"),
        tumour_input_name(settings, "c", elsewhere, "a_b"),
        tumour_input_name(settings, "c", elsewhere, "a-b"),
    }
    assert len(names) == 5 and all(len(n) <= 120 for n in names)


def test_comparison_write_failure_uses_cli_wording(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import onca.ui.routes_compare as routes

    make_pair(tmp_path)

    def full(*_a: object, **_k: object) -> None:
        raise OSError("disk full")

    monkeypatch.setattr(routes, "write_comparison", full)
    r = ui_client.post("/compare", data=compare_form())
    assert r.status_code == 200, r.text
    done = poll(ui_client, r.json()["job"], {"done", "failed"})
    assert done["state"] == "failed"
    assert "Comparison not written: disk full" in str(done)


def _set_evolution(path: Path, lines: list[str]) -> None:
    data = json.loads(path.read_text(encoding="utf-8"))
    data["evolution"] = lines
    path.write_text(json.dumps(data), encoding="utf-8")


def test_comparison_page_shows_evolution_section(ui_client: TestClient, tmp_path: Path) -> None:
    make_pair(tmp_path)
    name = make_comparison(ui_client)
    path = tmp_path / "comparisons" / name / "comparison.json"
    lines = [
        f"{LABEL_A}: Differs from TCGA STAD: 1 timing departure, 0 uncommon events <x>",
        "Shared timed events: none",
    ]
    _set_evolution(path, lines)
    page = ui_client.get(f"/comparison/{name}").text
    assert "<h2>Evolution path</h2>" in page
    assert "<li>" + html.escape(lines[0]) + "</li>" in page
    assert "<x>" not in page
    assert page.index("Evolution path</h2>") < page.index('<section id="figures"')


def test_comparison_page_without_evolution_lines(ui_client: TestClient, tmp_path: Path) -> None:
    make_pair(tmp_path)
    name = make_comparison(ui_client)
    path = tmp_path / "comparisons" / name / "comparison.json"
    _set_evolution(path, [])
    page = ui_client.get(f"/comparison/{name}").text
    assert "<h2>Evolution path</h2>" not in page
    data = json.loads(path.read_text(encoding="utf-8"))
    del data["evolution"]
    path.write_text(json.dumps(data), encoding="utf-8")
    assert "<h2>Evolution path</h2>" not in ui_client.get(f"/comparison/{name}").text
