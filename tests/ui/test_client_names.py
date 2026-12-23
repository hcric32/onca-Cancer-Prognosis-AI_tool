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
