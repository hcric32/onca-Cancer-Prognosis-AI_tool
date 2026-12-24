"""Background jobs: one daemon thread per job, polled by the browser."""

from __future__ import annotations

import logging
import threading
import time
import uuid
from collections.abc import Callable
from typing import Any, Literal

from onca.agent.egress import EgressBlocked
from onca.agent.model import ModelError
from onca.agent.report import ReportError
from onca.compare.tumourset import CompareError
from onca.errors import InputError
from onca.evidence.bundle import EvidenceError
from onca.figures.data import FigureError
from onca.figures.options import OptionError
from onca.params import ParamError

State = Literal["running", "waiting", "done", "failed", "cancelled"]

# The only exception classes whose message may be shown on a page.
ONCA_ERRORS: tuple[type[Exception], ...] = (
    InputError,
    ParamError,
    CompareError,
    FigureError,
    OptionError,
    EgressBlocked,
    ModelError,
    ReportError,
    EvidenceError,
)

log = logging.getLogger(__name__)


def error_text(exc: Exception) -> str:
    """The text a page may show for an exception: Onca's own messages, nothing else."""
    if isinstance(exc, ONCA_ERRORS):
        return str(exc)
    return f"Something went wrong ({type(exc).__name__})"


class Job:
    def __init__(self, kind: str, back: str | None = None) -> None:
        self.id = uuid.uuid4().hex
        self.kind = kind
        self.back = back  # where the job page's back link goes, when the kind alone is not enough
        self.form: dict[str, Any] | None = None  # the form's own values, to refill it
        self.state: State = "running"
        self.started = time.time()
        self.finished: float | None = None
        self.result: object | None = None
        self.error: str | None = None
        self.problems: list[str] = []
        self.redirect: str | None = None
        self.pending: dict[str, object] | None = None
        self.pending_id: str | None = None  # a fresh id for each request waiting for a decision
        self._lock = threading.Lock()
        self._decision_event: threading.Event | None = None
        self._decision: bool | None = None

    def elapsed_s(self) -> float:
        return (self.finished or time.time()) - self.started

    def wait_for_decision(self, request: dict[str, object], timeout_s: float) -> bool:
        """Show `request` to the page and block until decide() or the timeout.

        A timeout counts as Cancel (False).
        """
        event = threading.Event()
        with self._lock:
            self._decision_event = event
            self._decision = None
            self.pending = request
            self.pending_id = uuid.uuid4().hex
            self.state = "waiting"
        answered = event.wait(timeout_s)
        with self._lock:
            send = answered and self._decision is True
            self._decision_event = None
            self._decision = None
            self.pending = None
            self.pending_id = None
            if self.state == "waiting":
                self.state = "running"
        return send

    def decide(self, send: bool, pending_id: str | None = None) -> bool:
        """Answer a waiting request; ignored (False) when nothing is waiting, or when
        `pending_id` is given and is not the id of the request waiting now."""
        with self._lock:
            if pending_id is not None and pending_id != self.pending_id:
                return False  # an answer to a request the page showed earlier
            event, self._decision_event = self._decision_event, None
            if event is None:
                return False  # nothing waiting, or already answered: the first answer counts
            self._decision = send
            event.set()
            return True

    def _finish(
        self,
        state: State,
        *,
        result: object | None,
        error: str | None,
        problems: list[str] | None = None,
    ) -> None:
        with self._lock:
            self.problems = problems or []
            self.result = result
            self.error = error
            self.finished = time.time()
            self.state = state


class JobStore:
    def __init__(self) -> None:
        self._jobs: dict[str, Job] = {}
        self._lock = threading.Lock()

    def submit(
        self,
        kind: str,
        fn: Callable[[Job], object],
        *,
        back: str | None = None,
        form: dict[str, Any] | None = None,
    ) -> Job:
        job = Job(kind, back)
        job.form = form
        with self._lock:
            self._jobs[job.id] = job

        def run() -> None:
            try:
                result = fn(job)
            except Exception as exc:
                if not isinstance(exc, ONCA_ERRORS):
                    log.exception("job %s (%s) failed", job.id, kind)
                job._finish(
                    "failed",
                    result=None,
                    error=error_text(exc),
                    problems=list(getattr(exc, "problems", []))
                    if isinstance(exc, ONCA_ERRORS)
                    else [],
                )
            else:
                job._finish("done", result=result, error=None)

        threading.Thread(target=run, name=f"onca-job-{job.id[:8]}", daemon=True).start()
        return job

    def get(self, job_id: str) -> Job:
        with self._lock:
            return self._jobs[job_id]
