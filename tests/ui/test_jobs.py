"""Background jobs: states, error text rules, and the preview decision handshake."""

from __future__ import annotations

import threading
import time

import pytest
from fastapi.testclient import TestClient

from onca.agent.egress import EgressBlocked
from onca.errors import InputError
from onca.ui.jobs import Job, JobStore


def wait_for(job: Job, states: set[str], timeout: float = 30.0) -> None:
    deadline = time.monotonic() + timeout
    while job.state not in states:
        assert time.monotonic() < deadline, f"job stuck in {job.state}"
        time.sleep(0.01)


def test_job_success_and_failure_states() -> None:
    store = JobStore()
    ok = store.submit("t", lambda job: {"answer": 42})
    wait_for(ok, {"done"})
    assert ok.result == {"answer": 42}
    assert ok.error is None
    assert len(ok.id) == 32
    assert store.get(ok.id) is ok

    def bad_input(job: Job) -> object:
        raise InputError("bad")

    failed = store.submit("t", bad_input)
    wait_for(failed, {"failed"})
    assert failed.error == "bad"

    def blocked(job: Job) -> object:
        raise EgressBlocked("blocked by gate")

    gated = store.submit("t", blocked)
    wait_for(gated, {"failed"})
    assert gated.error == "blocked by gate"

    def unexpected(job: Job) -> object:
        raise KeyError("secret path /home/x")

    broken = store.submit("t", unexpected)
    wait_for(broken, {"failed"})
    assert broken.error == "Something went wrong (KeyError)"


def test_unknown_job_is_a_key_error() -> None:
    with pytest.raises(KeyError):
        JobStore().get("nope")


def _wait_job(
    store: JobStore, request: dict[str, object], timeout_s: float
) -> tuple[Job, list[bool]]:
    got: list[bool] = []

    def fn(job: Job) -> object:
        got.append(job.wait_for_decision(request, timeout_s))
        return "finished"

    return store.submit("t", fn), got


@pytest.mark.parametrize("send", [True, False])
def test_decide_returns_the_decision(send: bool) -> None:
    store = JobStore()
    job, got = _wait_job(store, {"n": 1}, 30.0)
    wait_for(job, {"waiting"})
    assert job.pending == {"n": 1}
    job.decide(send)
    wait_for(job, {"done"})
    assert got == [send]
    assert job.pending is None


def test_decision_timeout_counts_as_cancel() -> None:
    store = JobStore()
    job, got = _wait_job(store, {"n": 1}, 0.05)
    wait_for(job, {"done"})
    assert got == [False]
    assert job.pending is None


def test_decide_without_a_waiting_request_is_ignored() -> None:
    job = JobStore().submit("t", lambda job: threading.Event().wait(0.05))
    job.decide(True)
    wait_for(job, {"done"})


def test_waiting_state_is_visible_over_http(ui_client: TestClient) -> None:
    store: JobStore = ui_client.app.state.jobs  # type: ignore[attr-defined]
    job, _ = _wait_job(store, {"preview": "x"}, 30.0)
    wait_for(job, {"waiting"})
    body = ui_client.get(f"/job/{job.id}").json()
    assert body["state"] == "waiting"
    assert body["pending"] == {"preview": "x"}
    assert set(body) == {
        "back",
        "state",
        "elapsed_s",
        "error",
        "problems",
        "redirect",
        "pending",
        "pending_id",
        "pending_note",
        "result",
    }
    job.decide(True)
    wait_for(job, {"done"})
    body = ui_client.get(f"/job/{job.id}").json()
    assert body["state"] == "done"
    assert body["pending"] is None
    assert ui_client.get("/job/unknown").status_code == 404


def test_job_page_polls(ui_client: TestClient) -> None:
    store: JobStore = ui_client.app.state.jobs  # type: ignore[attr-defined]
    job = store.submit("t", lambda j: None)
    response = ui_client.get(f"/job/{job.id}/page")
    assert response.status_code == 200
    assert "Analysing" in response.text
    assert job.id in response.text
    assert ui_client.get("/job/unknown/page").status_code == 404


def test_decide_after_timeout_has_no_effect() -> None:
    store = JobStore()
    job, got = _wait_job(store, {"n": 1}, 0.05)
    wait_for(job, {"done"})
    job.decide(True)
    assert got == [False]
    assert job.pending is None


def test_decide_with_a_stale_id_is_ignored() -> None:
    store = JobStore()
    job, got = _wait_job(store, {"n": 1}, 30.0)
    wait_for(job, {"waiting"})
    current = job.pending_id
    assert current is not None
    assert job.decide(True, "stale") is False
    assert job.state == "waiting" and got == []
    assert job.decide(False, current) is True
    wait_for(job, {"done"})
    assert got == [False] and job.pending_id is None


def test_double_decide_first_wins() -> None:
    store = JobStore()
    job, got = _wait_job(store, {"n": 1}, 30.0)
    wait_for(job, {"waiting"})
    job.decide(False)
    job.decide(True)
    wait_for(job, {"done"})
    assert got == [False]
