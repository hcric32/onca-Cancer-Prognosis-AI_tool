from pathlib import Path

import pytest

from onca.agent.audit import AuditLog
from onca.agent.egress import MAX_USER_CHARS, EgressBlocked, EgressGate
from onca.agent.model import FakeModel, ModelError, ModelRequest, ModelResponse, text_response
from tests.agent.support import make_results


def req(content: str) -> ModelRequest:
    return ModelRequest(model="m", system="s", messages=[{"role": "user", "content": content}])


def gate(tmp_path: Path, fake: FakeModel, **kw: object) -> EgressGate:
    return EgressGate(fake, AuditLog(tmp_path), **kw)  # type: ignore[arg-type]


def test_send_audits_exactly_what_the_adapter_received(tmp_path: Path) -> None:
    fake = FakeModel([text_response("hi")])
    g = gate(tmp_path, fake)
    sent = g.send("report", req("hello"))
    sent_entry, entry = AuditLog(tmp_path).entries()
    assert sent_entry.outcome == "sent"
    assert sent_entry.request == fake.requests[0].model_dump(mode="json")
    assert entry.id == sent.audit_id and entry.outcome == "ok"
    assert entry.request_entry == sent_entry.id
    assert entry.response is not None and entry.response["text"] == "hi"


def test_audit_write_failure_before_send_sends_nothing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    fake = FakeModel([text_response("x")])
    g = gate(tmp_path, fake)

    def boom(*_a: object, **_k: object) -> None:
        raise OSError("disk full")

    monkeypatch.setattr(AuditLog, "record", boom)
    with pytest.raises(OSError, match="disk full"):
        g.send("report", req("hello"))
    assert fake.requests == []


def test_protected_identifier_blocks_send_and_is_not_logged(tmp_path: Path) -> None:
    fake = FakeModel([text_response("x")])
    g = gate(tmp_path, fake)
    g.protect("PATIENT-0042")
    with pytest.raises(EgressBlocked):
        g.send("report", req("about PATIENT-0042"))
    assert fake.requests == []
    [entry] = AuditLog(tmp_path).entries()
    assert entry.outcome == "blocked" and entry.request is None
    assert "PATIENT-0042" not in entry.model_dump_json()


def test_protect_results_covers_label_hash_and_result_ids(tmp_path: Path) -> None:
    results = make_results(label="CANARY-LBL-9")
    fake = FakeModel([])
    g = gate(tmp_path, fake)
    g.protect_results(results)
    first_id = next(iter(results.tool_results.values())).result_id
    for leak in ("CANARY-LBL-9", results.input_sha256, first_id):
        with pytest.raises(EgressBlocked):
            g.send("report", req(f"x {leak} y"))
    assert fake.requests == []
    assert all(e.outcome == "blocked" for e in AuditLog(tmp_path).entries())


def test_plain_word_label_does_not_block_payload_but_blocks_user_text(tmp_path: Path) -> None:
    fake = FakeModel([text_response("ok")])
    g = gate(tmp_path, fake)
    g.protect("tumour")
    g.send("report", req("This tumour shows no evidence of whole-genome doubling."))
    with pytest.raises(EgressBlocked, match="sample name"):
        g.screen_user_text("chat", "Is this Tumour unusual?")


@pytest.mark.parametrize(
    "text",
    [
        "x" * (MAX_USER_CHARS + 1),
        "Look at TCGA-AB-1234 please",
        "send it to jane.doe@example.org",
        "born 03/04/1961",
        "DOB: 1961",
    ],
)
def test_screen_user_text_blocks(tmp_path: Path, text: str) -> None:
    g = gate(tmp_path, FakeModel([]))
    with pytest.raises(EgressBlocked):
        g.screen_user_text("chat", text)
    [entry] = AuditLog(tmp_path).entries()
    assert entry.outcome == "blocked" and text not in entry.model_dump_json()


def test_screen_user_text_allows_ordinary_questions(tmp_path: Path) -> None:
    gate(tmp_path, FakeModel([])).screen_user_text("chat", "Is 8q gained? What does CX3 mean?")


def test_declined_preview_sends_nothing(tmp_path: Path) -> None:
    fake = FakeModel([text_response("x")])
    g = gate(tmp_path, fake, confirm=lambda _r: False)
    with pytest.raises(EgressBlocked, match="preview"):
        g.send("chat", req("q"))
    assert fake.requests == []
    [entry] = AuditLog(tmp_path).entries()
    assert entry.outcome == "blocked" and entry.request is None


def test_model_error_is_audited_and_reraised(tmp_path: Path) -> None:
    def boom(_r: ModelRequest) -> ModelResponse:
        raise ModelError("network", "offline")

    g = gate(tmp_path, FakeModel([boom]))
    with pytest.raises(ModelError):
        g.send("report", req("q"))
    sent_entry, err = AuditLog(tmp_path).entries()
    assert sent_entry.outcome == "sent"
    assert err.outcome == "error" and err.reason == "offline"
    assert err.request_entry == sent_entry.id


def test_refusal_is_audited_as_refused(tmp_path: Path) -> None:
    g = gate(tmp_path, FakeModel([text_response("", stop_reason="refusal")]))
    sent = g.send("report", req("q"))
    entry = AuditLog(tmp_path).get(sent.audit_id)
    assert entry is not None and entry.outcome == "refused"
