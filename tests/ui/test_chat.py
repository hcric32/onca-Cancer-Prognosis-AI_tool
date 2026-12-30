"""The chat panel (browser-UI Task 7): background turns, preview, re-run cards, inline figures,
attach input and usage. Fake model only; synthetic data only."""

from __future__ import annotations

import hashlib
import json
import re
import shutil
import threading
import time
from pathlib import Path
from typing import Any

import pytest
from fastapi.testclient import TestClient

from onca.agent.audit import AuditLog
from onca.agent.chat import REWRITE_PREVIEW
from onca.agent.commands import print_turn
from onca.agent.egress import EgressGate
from onca.agent.model import (
    FakeModel,
    ModelError,
    ModelRequest,
    ToolCall,
    text_response,
    tool_response,
)
from onca.agent.sessions import single_session
from onca.config import approx_usd
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.genome import GenomeBuild
from onca.ingest.formats import load_profile
from onca.results import write_results
from onca.tools.registry import default_tools
from onca.ui import chat as chat_mod
from onca.ui.chat import NO_KEY, ChatHandle, ChatRegistry
from tests.agent.support import answer_json, claim
from tests.agent.test_canary import SPLIT_START, _path_forms, _split_chr5
from tests.agent.test_draw import draw
from tests.agent.test_reruns import rerun, setting
from tests.compare.helpers import AMP, base_specs
from tests.helpers import make_profile
from tests.test_cin_signatures import FakeBackend
from tests.test_cli import write_segments

LABEL = "CANARY-UI-7q"
NAME = "canary-ui-7q-20261023T101010"
ANSWER = answer_json(
    claim("Ploidy {ploidy.ploidy}.", ["r1"]),
    claim("CCND1 copy number {gene_cn.genes.CCND1.copy_number}.", ["r1"]),
    claim("ABCB1 copy number {gene_cn.genes.ABCB1.copy_number}.", ["r1"]),  # removed: unknown
)


@pytest.fixture(autouse=True)
def _api_key(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("ANTHROPIC_API_KEY", "test-key-not-real")


def make_analysis(tmp_path: Path, *, store_input: bool = True) -> tuple[Path, Path]:
    """An analysis (with evidence) made from a real segments file: chr11's amplification is
    total 6 (amplified at the default factor, not at 3.5) and chr5 has a split at SPLIT_START."""
    specs = [
        (c, s, e, 6.0, 4.0, 2.0) if (c, s, e) == AMP else (c, s, e, t, ma, mi)
        for c, s, e, t, ma, mi in _split_chr5(base_specs())
    ]
    src = tmp_path / "src"
    src.mkdir(exist_ok=True)
    seg = write_segments(src / f"{LABEL}.tsv", make_profile(specs, label=LABEL))
    profile = load_profile(seg, GenomeBuild.GRCH38)
    results, bundle = run_analysis_with_evidence(profile, default_tools(FakeBackend()))
    folder = tmp_path / "analyses" / NAME
    folder.mkdir(parents=True)
    write_results(results, folder / "results.json")
    write_bundle(bundle, folder, folder / "results.json")
    if store_input:
        inputs = tmp_path / "ui" / "inputs" / NAME
        inputs.mkdir(parents=True)
        shutil.copy2(seg, inputs / seg.name)
    return folder / "results.json", seg


def use_fake(monkeypatch: pytest.MonkeyPatch, responses: list[Any]) -> FakeModel:
    fake = FakeModel(responses)
    monkeypatch.setattr(chat_mod, "make_adapter", lambda: fake)
    return fake


def registry(client: TestClient) -> ChatRegistry:
    return client.app.state.chats  # type: ignore[attr-defined, no-any-return]


def open_chat(client: TestClient, *, preview: bool = False) -> tuple[str, list[str]]:
    r = client.post("/chat/open", data={"kind": "analysis", "name": NAME, "preview": preview})
    assert r.status_code == 200, r.text
    body = r.json()
    handle = registry(client).get(body["chat"])
    # Re-runs use the synthetic CIN backend, as the agent tests do.
    handle.session.tools_factory = lambda: default_tools(FakeBackend())
    return body["chat"], body["notes"]


def ask(client: TestClient, chat: str, text: str) -> str:
    r = client.post(f"/chat/{chat}/ask", data={"text": text})
    assert r.status_code == 200, r.text
    return str(r.json()["job"])


def poll(client: TestClient, job: str, states: set[str], timeout: float = 120.0) -> dict[str, Any]:
    deadline = time.monotonic() + timeout
    while True:
        body: dict[str, Any] = client.get(f"/job/{job}").json()
        if body["state"] in states:
            return body
        assert time.monotonic() < deadline, f"job stuck in {body['state']}"
        time.sleep(0.02)


def turn(client: TestClient, chat: str, text: str) -> dict[str, Any]:
    body = poll(client, ask(client, chat, text), {"done", "failed"})
    assert body["state"] == "done", body
    result: dict[str, Any] = body["result"]
    return result


def cli_lines(view: dict[str, Any]) -> list[str]:
    """What print_turn would print for a turn whose view this is (no file lines)."""
    return [
        *(f"! {line}" for line in view["lead"]),
        *(f"* {c}" for c in view["claims"]),
        *view["closing"],
        *(f"[removed: not grounded - {r}]" for r in view["removed"]),
        *(f"Note: {n}" for n in view["notes"]),
        *([view["problem"]] if view["problem"] else []),
    ]


def test_ask_returns_turn_view_same_text_as_cli(
    ui_client: TestClient,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    results_path, _ = make_analysis(tmp_path)
    use_fake(monkeypatch, [text_response(ANSWER)])
    chat, _ = open_chat(ui_client)
    view = turn(ui_client, chat, "What is the ploidy?")
    assert view["question"] == "What is the ploidy?"
    assert len(view["claims"]) == 2 and view["removed"] == ["unknown value"], json.dumps(view)

    cli_fake = FakeModel([text_response(ANSWER)])
    setup = single_session(
        results_path,
        EgressGate(cli_fake, AuditLog(tmp_path / "cli-audit")),
        input_file=None,
        reference=None,
    )
    capsys.readouterr()
    print_turn(setup.session.ask("What is the ploidy?"))
    printed = capsys.readouterr().out.splitlines()
    assert printed == cli_lines(view)


def test_one_turn_at_a_time(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    release = threading.Event()

    def slow(_request: ModelRequest) -> Any:
        assert release.wait(30)
        return text_response(ANSWER)

    use_fake(monkeypatch, [slow, text_response(ANSWER)])
    chat, _ = open_chat(ui_client)
    first = ask(ui_client, chat, "What is the ploidy?")
    second = ui_client.post(f"/chat/{chat}/ask", data={"text": "And again?"})
    assert second.status_code == 409
    assert second.json()["error"] == "A question is still being answered."
    release.set()
    assert poll(ui_client, first, {"done", "failed"})["state"] == "done"
    assert turn(ui_client, chat, "And again?")["claims"]


def test_preview_waits_then_send(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    fake = use_fake(monkeypatch, [text_response(ANSWER)])
    chat, _ = open_chat(ui_client, preview=True)
    job = ask(ui_client, chat, "What is the ploidy?")
    waiting = poll(ui_client, job, {"waiting", "done", "failed"})
    assert waiting["state"] == "waiting"
    assert waiting["pending"]["model"] and waiting["pending"]["messages"]
    assert fake.requests == []
    assert len(waiting["pending_id"]) == 32
    send = {"send": "true", "pending_id": waiting["pending_id"]}
    assert ui_client.post(f"/job/{job}/decide", data=send).status_code == 200
    done = poll(ui_client, job, {"done", "failed"})
    assert done["state"] == "done" and done["result"]["claims"]
    assert len(fake.requests) == 1


def test_preview_says_why_a_second_request_follows_the_answer(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    kept = claim("Ploidy is {ploidy.ploidy}.", ["r1"])
    cut = claim("Two genes tie.", ["r1"])
    use_fake(monkeypatch, [text_response(answer_json(kept, cut))])
    chat, _ = open_chat(ui_client, preview=True)
    job = ask(ui_client, chat, "What is the ploidy?")
    first = poll(ui_client, job, {"waiting", "done", "failed"})
    assert first["pending_note"] == ""  # the question itself
    url = f"/job/{job}/decide"
    ui_client.post(url, data={"send": "true", "pending_id": first["pending_id"]})
    second = first
    for _ in range(200):
        second = poll(ui_client, job, {"waiting", "done", "failed"})
        if second["pending_id"] not in (None, first["pending_id"]):
            break
        time.sleep(0.05)
    assert second["pending_note"] == REWRITE_PREVIEW
    ui_client.post(url, data={"send": "false", "pending_id": second["pending_id"]})
    done = poll(ui_client, job, {"done", "failed"})
    assert len(done["result"]["claims"]) == 1 and not done["result"].get("problem")


def test_preview_cancel_sends_nothing(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    fake = use_fake(monkeypatch, [text_response(ANSWER)])
    chat, _ = open_chat(ui_client, preview=True)
    job = ask(ui_client, chat, "What is the ploidy?")
    waiting = poll(ui_client, job, {"waiting", "done", "failed"})
    assert waiting["state"] == "waiting"
    cancel = {"send": "false", "pending_id": waiting["pending_id"]}
    assert ui_client.post(f"/job/{job}/decide", data=cancel).status_code == 200
    done = poll(ui_client, job, {"done", "failed"})
    assert done["state"] == "done"
    assert done["result"]["claims"] == []
    assert done["result"]["problem"] == "Not sent: declined at preview."
    assert fake.requests == []
    # The chat is free again.
    assert ui_client.post(f"/chat/{chat}/ask", data={"text": "x"}).status_code == 200


def test_decide_answers_only_the_request_shown(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    lookup = ToolCall(id="e", name="evidence", input={"finding": "wgd", "run": None})
    fake = use_fake(monkeypatch, [tool_response([lookup]), text_response(ANSWER)])
    chat, _ = open_chat(ui_client, preview=True)
    job = ask(ui_client, chat, "Why is that the WGD call?")
    first = poll(ui_client, job, {"waiting", "done", "failed"})
    assert first["state"] == "waiting"
    url = f"/job/{job}/decide"
    # No id, or an id that was never shown: refused, nothing sent, still waiting.
    assert ui_client.post(url, data={"send": "true"}).status_code == 422
    stale = ui_client.post(url, data={"send": "true", "pending_id": "0" * 32})
    assert stale.status_code == 409 and stale.json()["ok"] is False
    assert fake.requests == []
    assert ui_client.get(f"/job/{job}").json()["pending_id"] == first["pending_id"]
    assert ui_client.post(url, data={"send": "true", "pending_id": first["pending_id"]}).json() == {
        "ok": True
    }
    deadline = time.monotonic() + 30
    while True:
        second = ui_client.get(f"/job/{job}").json()
        if second["state"] == "waiting" and second["pending_id"] != first["pending_id"]:
            break
        assert time.monotonic() < deadline and second["state"] in ("running", "waiting")
        time.sleep(0.02)
    assert len(fake.requests) == 1
    # Answering the first request again does not approve the second one.
    old = ui_client.post(url, data={"send": "true", "pending_id": first["pending_id"]})
    assert old.status_code == 409
    time.sleep(0.1)
    assert len(fake.requests) == 1
    assert ui_client.get(f"/job/{job}").json()["state"] == "waiting"
    ok = ui_client.post(url, data={"send": "true", "pending_id": second["pending_id"]})
    assert ok.status_code == 200
    done = poll(ui_client, job, {"done", "failed"})
    assert done["state"] == "done" and done["result"]["claims"]
    assert len(fake.requests) == 2


def test_preview_turned_on_during_a_question_stops_its_next_request(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    lookup = ToolCall(id="e", name="evidence", input={"finding": "wgd", "run": None})
    reached, go = threading.Event(), threading.Event()

    def first(_request: ModelRequest) -> Any:
        reached.set()
        assert go.wait(30)
        return tool_response([lookup])

    fake = use_fake(monkeypatch, [first, text_response(ANSWER)])
    chat, _ = open_chat(ui_client)
    job = ask(ui_client, chat, "Why is that the WGD call?")
    assert reached.wait(30)  # the first request went out with preview off
    r = ui_client.post(f"/chat/{chat}/preview", data={"on": "true"})
    assert r.json() == {"preview": True}
    assert ui_client.get(f"/chat/{chat}/history").json()["preview"] is True
    go.set()
    waiting = poll(ui_client, job, {"waiting", "done", "failed"})
    assert waiting["state"] == "waiting" and len(fake.requests) == 1
    # Turned off again: the request on screen still needs its answer.
    ui_client.post(f"/chat/{chat}/preview", data={"on": "false"})
    assert ui_client.get(f"/job/{job}").json()["state"] == "waiting"
    cancel = {"send": "false", "pending_id": waiting["pending_id"]}
    ui_client.post(f"/job/{job}/decide", data=cancel)
    done = poll(ui_client, job, {"done", "failed"})
    assert done["result"]["problem"] == "Not sent: declined at preview."
    assert len(fake.requests) == 1


def test_a_question_can_turn_preview_on_but_never_off(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    fake = use_fake(monkeypatch, [])
    chat, _ = open_chat(ui_client)
    for sent in ("true", "false"):
        r = ui_client.post(f"/chat/{chat}/ask", data={"text": "Ploidy?", "preview": sent})
        waiting = poll(ui_client, r.json()["job"], {"waiting", "done", "failed"})
        assert waiting["state"] == "waiting"
        cancel = {"send": "false", "pending_id": waiting["pending_id"]}
        ui_client.post(f"/job/{r.json()['job']}/decide", data=cancel)
        poll(ui_client, r.json()["job"], {"done"})
    assert fake.requests == []


def test_preview_timeout_is_cancel(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    monkeypatch.setattr(chat_mod, "PREVIEW_TIMEOUT_S", 0.1)
    fake = use_fake(monkeypatch, [text_response(ANSWER)])
    chat, _ = open_chat(ui_client, preview=True)
    done = poll(ui_client, ask(ui_client, chat, "What is the ploidy?"), {"done", "failed"})
    assert done["state"] == "done"
    assert done["result"]["problem"] == "Not sent: declined at preview."
    assert fake.requests == []


def test_a_failed_question_still_shows_what_it_used_and_made(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)

    def fail(_request: ModelRequest) -> Any:
        raise ModelError("server", "down")

    first = tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])])
    first = first.model_copy(update={"input_tokens": 50_000, "output_tokens": 1_000})
    use_fake(monkeypatch, [first, fail])
    chat, _ = open_chat(ui_client)
    view = turn(ui_client, chat, "What if?")
    assert view["problem"] == "Model problem: down"
    assert (view["tokens_in"], view["tokens_out"]) == (50_000, 1_000)
    [note] = view["notes"]
    assert re.match(r"Re-run x1 saved in \S", note)
    used = ui_client.get(f"/chat/{chat}/usage").json()
    assert used["approx_usd"] == pytest.approx(0.22)  # 50,000 x $4 + 1,000 x $20 per million


def _no_browser(monkeypatch: pytest.MonkeyPatch) -> None:
    def fail(*_a: object) -> bool:
        raise AssertionError("a browser was opened")

    monkeypatch.setattr("onca.agent.workspace.open_url", fail)
    monkeypatch.setattr("onca.agent.workspace.open_in_browser", fail)


def test_rerun_card_and_inline_figure(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    _no_browser(monkeypatch)
    use_fake(
        monkeypatch,
        [
            tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])]),
            text_response(answer_json()),
            tool_response([draw(run="x1", figure="fig1")]),
            text_response(answer_json()),
        ],
    )
    chat, notes = open_chat(ui_client)
    assert not any("Re-runs are off" in n for n in notes)
    first = turn(ui_client, chat, "What if amplification needed more copies?")
    [card] = first["runs"]
    assert card["name"] == "x1" and card["scope"] == "whole genome"
    assert card["settings"] == {"gene.amp_ploidy_factor": "3.5"}
    diff = card["diff"]
    assert set(diff) >= {"calls_changed", "borderline_changed", "values_moved", "not_rerun"}
    assert diff["calls_changed"], diff
    assert "{x1:" not in json.dumps(diff)  # every slot filled locally

    second = turn(ui_client, chat, "Draw the re-run")
    [drawing] = second["drawings"]
    assert drawing["figures"] == ["fig1"] and drawing["run"] == "x1"
    assert (Path(drawing["folder"]) / "fig1.vl.json").is_file()  # the card says where
    url = drawing["urls"]["fig1"]
    assert url == f"/chat/{chat}/figure/0/fig1"
    spec = ui_client.get(url)
    assert spec.status_code == 200
    assert "$schema" in spec.json()
    assert ui_client.get(f"/chat/{chat}/figure/1/fig1").status_code == 404
    assert ui_client.get(f"/chat/{chat}/figure/0/fig2").status_code == 404
    assert ui_client.get(f"/chat/{chat}/figure/-1/fig1").status_code in (404, 422)
    assert ui_client.get(f"/chat/{'0' * 32}/figure/0/fig1").status_code == 404


def test_attach_input_enables_reruns(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _, seg = make_analysis(tmp_path, store_input=False)
    use_fake(monkeypatch, [])
    _, notes = open_chat(ui_client)
    assert any(n.startswith("Re-runs are off: ") for n in notes)
    r = ui_client.post(
        f"/analysis/{NAME}/input",
        files={"file": ("../my tumour (1).tsv", seg.read_bytes())},
    )
    assert r.status_code == 200, r.text
    assert r.json() == {"ok": True}
    stored = list((tmp_path / "ui" / "inputs" / NAME).iterdir())
    assert [p.name for p in stored] == ["my_tumour_1_.tsv"]
    assert stored[0].read_bytes() == seg.read_bytes()
    assert not any((tmp_path / "ui" / "uploads").iterdir())
    chat, notes = open_chat(ui_client)
    assert not any("Re-runs are off" in n for n in notes)
    assert registry(ui_client).get(chat).session.can_rerun


def test_attach_wrong_input_refused_with_reason(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path, store_input=False)
    other = b"chromosome\tstart\tend\ttotal_cn\n1\t1\t1000000\t2\n"
    r = ui_client.post(f"/analysis/{NAME}/input", files={"file": ("other.tsv", other)})
    assert r.status_code == 400
    assert "checksum differs" in r.json()["error"]
    assert not (tmp_path / "ui" / "inputs" / NAME).exists()
    bad = ui_client.post(f"/analysis/{NAME}/input", files={"file": ("x.tsv", b"")})
    assert bad.status_code == 400 and bad.json()["error"] == "The file is empty."
    assert ui_client.post("/analysis/nope/input", files={"file": ("x", b"1")}).status_code == 404


def test_no_api_key_message(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    monkeypatch.delenv("ANTHROPIC_API_KEY")
    made: list[int] = []
    monkeypatch.setattr(chat_mod, "make_adapter", lambda: made.append(1))
    r = ui_client.post("/chat/open", data={"kind": "analysis", "name": NAME, "preview": False})
    assert r.status_code == 400
    assert r.json()["error"] == NO_KEY
    assert NO_KEY == (
        "Chat needs an Anthropic API key. Set ANTHROPIC_API_KEY in the environment that runs "
        "`onca ui`, then restart it."
    )
    assert made == [] and registry(ui_client).count() == 0
    page = ui_client.get(f"/analysis/{NAME}").text
    assert "Chat needs an Anthropic API key." in page
    assert 'id="chat-form"' not in page


def test_turn_errors_show_onca_text(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)

    def broken(_request: ModelRequest) -> Any:
        raise ModelError("server", "The model service had a problem.")

    fake = use_fake(monkeypatch, [broken])
    chat, _ = open_chat(ui_client)
    view = turn(ui_client, chat, f"What about {LABEL}?")
    assert view["notes"] == []
    assert view["problem"] == (
        "The message contains the sample name or an input file name or path. Nothing was "
        "sent; please rephrase."
    )
    assert fake.requests == []
    view = turn(ui_client, chat, "What is the ploidy?")
    assert view["problem"] == "Model problem: The model service had a problem."


def test_audit_failure_uses_snapshot_wording(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    use_fake(monkeypatch, [text_response(ANSWER)])
    chat, _ = open_chat(ui_client)

    def fail(*_a: object, **_k: object) -> None:
        raise OSError("disk full")

    monkeypatch.setattr(AuditLog, "record", fail)
    view = turn(ui_client, chat, "What is the ploidy?")
    assert view["problem"] == (
        "Audit problem: The audit log could not be written (disk full). Nothing was sent."
    )


def _sweep_responses() -> list[Any]:
    done = text_response(answer_json())
    style = [{"option": "fig.colours.deep_deletion", "value": "#FF0000"}]
    return [
        tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])]),
        done,
        tool_response([ToolCall(id="e", name="evidence", input={"finding": "wgd", "run": "x1"})]),
        done,
        tool_response([draw(run="x1", figure="fig1", style=style)]),
        done,
        tool_response([draw(zoom="chr8")]),
        done,
    ]


def _run_sweep(client: TestClient) -> tuple[str, ChatHandle]:
    chat, _ = open_chat(client)
    for q in ("Re-run", "Why?", "Draw the re-run", "Show chromosome 8"):
        view = turn(client, chat, q)
        assert not any("could not" in n.lower() for n in view["notes"]), view
    return chat, registry(client).get(chat)


def test_ui_chat_egress_sweep(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_path, seg = make_analysis(tmp_path)
    assert LABEL in results_path.read_text()  # present locally
    assert any(s.start == SPLIT_START for s in load_profile(seg, GenomeBuild.GRCH38).segments)
    _no_browser(monkeypatch)
    fake = use_fake(monkeypatch, _sweep_responses())
    chat, handle = _run_sweep(ui_client)
    session_id = handle.session.workspace.session_id
    root = handle.session.workspace.root
    assert (root / "runs" / "x1").is_dir() and (root / "figures").is_dir()
    assert len(fake.requests) == 8
    returned = [
        b
        for r in fake.requests
        if isinstance(r.messages[-1]["content"], list)
        for b in r.messages[-1]["content"]
        if b.get("type") == "tool_result"
    ]
    assert len(returned) == 4 and all(b.get("is_error") is not True for b in returned)
    blob = "\n".join(json.dumps(r.model_dump(mode="json")) for r in fake.requests)
    forbidden = [
        LABEL,
        NAME,
        seg.name,
        chat,
        session_id,
        "runs/",
        "figures/",
        "index.html",
        str(SPLIT_START),
        f"{SPLIT_START:,}",
        *_path_forms(tmp_path),
    ]
    for value in forbidden:
        assert value not in blob, value
    assert re.search(r"[\\/]chat[\\/]", blob) is None


def _digest(folder: Path) -> dict[str, str]:
    return {
        p.relative_to(folder).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(folder.rglob("*"))
        if p.is_file()
    }


def test_ui_session_no_touch(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_path, _ = make_analysis(tmp_path)
    folder = results_path.parent
    before = _digest(folder)
    _no_browser(monkeypatch)
    use_fake(monkeypatch, _sweep_responses())
    _run_sweep(ui_client)
    r = ui_client.post(f"/analysis/{NAME}/export", data={"formats": ["svg"]})
    assert r.status_code == 200, r.text
    assert _digest(folder) == before


def test_usage_tokens_and_approx_cost(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    make_analysis(tmp_path)
    use_fake(
        monkeypatch,
        [
            text_response(ANSWER, input_tokens=1200, output_tokens=300),
            text_response(ANSWER, input_tokens=1000, output_tokens=200),
        ],
    )
    chat, _ = open_chat(ui_client)
    assert ui_client.get(f"/chat/{chat}/usage").json() == {
        "tokens_in": 0,
        "tokens_out": 0,
        "approx_usd": 0.0,
    }
    first = turn(ui_client, chat, "What is the ploidy?")
    assert (first["tokens_in"], first["tokens_out"]) == (1200, 300)
    turn(ui_client, chat, "And again?")
    usage = ui_client.get(f"/chat/{chat}/usage").json()
    assert usage["tokens_in"] == 2200 and usage["tokens_out"] == 500
    assert usage["approx_usd"] == pytest.approx((2200 * 4.0 + 500 * 20.0) / 1e6)
    assert ui_client.get(f"/chat/{'0' * 32}/usage").status_code == 404


def test_approx_usd_price_table() -> None:
    assert approx_usd("claude-opus-5-5", 1_000_000, 1_000_000) == pytest.approx(24.0)
    assert approx_usd("some-other-model", 10, 10) is None


def test_browser_made_analysis_reruns_under_its_own_label(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An analysis made with POST /analyse keeps its input as ui/inputs/<name>/input.<ext>; a
    re-run must still carry the analysis's sample label, not "input", so a question that says
    "input" is not refused and the re-run's results are not headed "sample: input"."""
    from tests.ui.test_analyse import finish, post_analysis, segments_bytes

    _no_browser(monkeypatch)
    resp = post_analysis(ui_client, segments_bytes(tmp_path), filename="TUMOUR-A1.tsv")
    job = finish(ui_client, resp.json()["job"])
    assert job.state == "done", job.error
    name = (job.redirect or "").removeprefix("/analysis/")
    analysed = json.loads((tmp_path / "analyses" / name / "results.json").read_text())
    assert analysed["sample_label"] == "TUMOUR-A1"
    stored = list((tmp_path / "ui" / "inputs" / name).iterdir())
    assert [p.name for p in stored] == ["input.tsv"]

    fake = use_fake(
        monkeypatch,
        [
            tool_response([rerun(settings=[setting("gene.amp_ploidy_factor", 3.5)])]),
            text_response(answer_json()),
            text_response(ANSWER),
        ],
    )
    r = ui_client.post("/chat/open", data={"kind": "analysis", "name": name, "preview": False})
    assert r.status_code == 200, r.text
    chat = r.json()["chat"]
    registry(ui_client).get(chat).session.tools_factory = lambda: default_tools(FakeBackend())
    first = turn(ui_client, chat, "What if amplification needed more copies?")
    [card] = first["runs"]
    rerun_results = json.loads((Path(card["folder"]) / "results.json").read_text())
    assert rerun_results["sample_label"] == "TUMOUR-A1"
    second = turn(ui_client, chat, "Which input file settings matter most?")
    assert second["problem"] is None, second
    assert len(fake.requests) == 3
