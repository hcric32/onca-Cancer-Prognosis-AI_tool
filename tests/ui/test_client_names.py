"""The names of the files a user uploads never leave in a chat question, though Onca stores the
files under names of its own (M1b spec 4.3)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from onca.agent.egress import EgressGate
from onca.agent.model import FakeModel, text_response
from onca.subclonal import backend
from onca.ui import chat as chat_mod
from onca.ui import client_names
from onca.ui.chat import NAMES_NOT_SCREENED
from tests.agent.support import answer_json, claim
from tests.ui.test_analyse import finish, segments_bytes
from tests.ui.test_upload_mutations import Fake, maf_bytes

SEGMENTS = "Doe_Jane_1961_segments.tsv"
MUTATIONS = "Roe Mary 77.maf"
BARCODE = "DOE-MRN-778812"


@pytest.fixture(autouse=True)
def _api_key(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("ANTHROPIC_API_KEY", "test-key-not-real")
    monkeypatch.setattr(backend, "run_pyclone", Fake())


def _two_samples(tmp_path: Path) -> bytes:
    lines = segments_bytes(tmp_path).decode().splitlines()
    rows = [f"{s}\t{row}" for s in ("S-A", "S-B") for row in lines[1:]]
    return "\n".join([f"sample\t{lines[0]}", *rows]).encode()


def _analysed(client: TestClient, tmp_path: Path, barcode: str = BARCODE, **fields: str) -> str:
    maf = maf_bytes().replace(b"\tT1\t", f"\t{barcode}\t".encode())
    resp = client.post(
        "/analyse",
        data={"build": "GRCh38", "cancer_type": "BRCA", "sample": "S-A", "purity": "0.6", **fields},
        files={"file": (SEGMENTS, _two_samples(tmp_path)), "mutations": (MUTATIONS, maf)},
    )
    job = finish(client, resp.json()["job"])
    assert job.state == "done", job.error
    return str(job.redirect).removeprefix("/analysis/")


def _ask(client: TestClient, name: str, text: str) -> str | None:
    opened = client.post("/chat/open", data={"kind": "analysis", "name": name})
    assert opened.status_code == 200, opened.text
    resp = client.post(f"/chat/{opened.json()['chat']}/ask", data={"text": text})
    job = finish(client, resp.json()["job"])
    assert isinstance(job.result, dict), job.error
    return job.result["problem"]


@pytest.mark.parametrize(
    "text",
    [
        f"In {SEGMENTS}, what is the ploidy?",
        "In Doe Jane 1961 segments, what is the ploidy?",
        f"Does {MUTATIONS} matter?",
        "Does roe_mary_77 matter?",
        f"What is the ploidy of {BARCODE}?",
        "What is the ploidy of DOE MRN 778812?",
    ],
)
def test_uploaded_names_are_blocked_in_questions(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, text: str
) -> None:
    fake = FakeModel([text_response(answer_json(claim("Done.", ["r1"])))])
    monkeypatch.setattr(chat_mod, "make_adapter", lambda: fake)
    problem = _ask(ui_client, _analysed(ui_client, tmp_path), text)
    assert problem is not None and "sample name or an input file name" in problem
    assert fake.requests == []


def test_ordinary_question_passes_with_a_generic_mutation_sample(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    fake = FakeModel([text_response(answer_json(claim("Done.", ["r1"])))])
    monkeypatch.setattr(chat_mod, "make_adapter", lambda: fake)
    name = _analysed(ui_client, tmp_path, barcode="TUMOR")
    assert _ask(ui_client, name, "Is this tumor doubled? Which segments show it?") is None
    blob = json.dumps(fake.requests[0].model_dump(mode="json"))
    assert "Doe_Jane" not in blob and "Roe Mary" not in blob


def test_attached_file_keeps_its_own_name_screened(ui_client: TestClient, tmp_path: Path) -> None:
    name = _analysed(ui_client, tmp_path)
    resp = ui_client.post(
        f"/analysis/{name}/input", files={"file": ("Poe Ann 5.tsv", _two_samples(tmp_path))}
    )
    assert resp.status_code == 200, resp.text
    settings = ui_client.app.state.settings  # type: ignore[attr-defined]
    seen: list[str] = []

    class Spy(EgressGate):
        def __init__(self) -> None: ...

        def protect_client_names(self, files, samples):  # type: ignore[no-untyped-def]
            seen.extend([*files, *samples])

    from onca.ui.client_names import protect_client_names

    protect_client_names(settings, name, Spy())
    assert set(seen) == {SEGMENTS, MUTATIONS, BARCODE, "Poe Ann 5.tsv"}


def _names_file(tmp_path: Path, name: str) -> Path:
    return tmp_path / "ui" / "input_names" / f"{name}.json"


def _notes(client: TestClient, name: str) -> list[str]:
    opened = client.post("/chat/open", data={"kind": "analysis", "name": name})
    assert opened.status_code == 200, opened.text
    notes: list[str] = opened.json()["notes"]
    return notes


def _attach(client: TestClient, name: str, filename: str, content: bytes) -> dict[str, object]:
    resp = client.post(f"/analysis/{name}/input", files={"file": (filename, content)})
    assert resp.status_code == 200, resp.text
    body: dict[str, object] = resp.json()
    return body


def test_no_note_when_every_name_is_known(ui_client: TestClient, tmp_path: Path) -> None:
    name = _analysed(ui_client, tmp_path)
    assert NAMES_NOT_SCREENED not in _notes(ui_client, name)
    _attach(ui_client, name, "Poe Ann 5.tsv", _two_samples(tmp_path))
    assert NAMES_NOT_SCREENED not in _notes(ui_client, name)


@pytest.mark.parametrize("damaged", ["", "[]", '{"files": 3}', "\udce9"])
def test_chat_opens_and_says_so_when_the_names_file_is_damaged(
    ui_client: TestClient, tmp_path: Path, damaged: str
) -> None:
    name = _analysed(ui_client, tmp_path)
    _names_file(tmp_path, name).write_bytes(damaged.encode("utf-8", "surrogateescape"))
    assert _notes(ui_client, name)[-1] == NAMES_NOT_SCREENED
    # Attaching the segments file saves its name, but the lost ones are still not screened.
    assert _attach(ui_client, name, "Poe Ann 5.tsv", _two_samples(tmp_path)) == {"ok": True}
    assert _notes(ui_client, name)[-1] == NAMES_NOT_SCREENED
    assert _ask(ui_client, name, "What of Poe Ann 5?") is not None


def test_chat_says_so_when_no_names_were_saved(ui_client: TestClient, tmp_path: Path) -> None:
    name = _analysed(ui_client, tmp_path)
    _names_file(tmp_path, name).unlink()
    assert _notes(ui_client, name)[-1] == NAMES_NOT_SCREENED


def test_a_failed_save_keeps_the_names_saved_before(
    ui_client: TestClient, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    name = _analysed(ui_client, tmp_path)
    before = _names_file(tmp_path, name).read_bytes()
    real = Path.write_text

    def disk_full(self: Path, *a: object, **k: object) -> int:
        if self.parent.name == "input_names":
            self.touch()
            raise OSError("No space left on device")
        return real(self, *a, **k)  # type: ignore[arg-type]

    monkeypatch.setattr(Path, "write_text", disk_full)
    body = _attach(ui_client, name, "Poe Ann 5.tsv", _two_samples(tmp_path))
    # The file is attached; that its name is not screened is said now and in each chat.
    assert body == {"ok": True, "note": client_names.NAME_NOT_SAVED}
    assert [p.name for p in (tmp_path / "ui" / "input_names").iterdir()] == [f"{name}.json"]
    assert _names_file(tmp_path, name).read_bytes() == before
    assert _notes(ui_client, name)[-1] == NAMES_NOT_SCREENED
    monkeypatch.undo()
    monkeypatch.setenv("ANTHROPIC_API_KEY", "test-key-not-real")
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    assert _ask(ui_client, name, f"What of {MUTATIONS}?") is not None  # still screened
