"""The GitHub checks must not hide each other: before 2026-12-24 a type error stopped the tests."""

from pathlib import Path
from typing import Any

import yaml

WORKFLOW = Path(__file__).parents[1] / ".github" / "workflows" / "ci.yml"


def _jobs() -> dict[str, Any]:
    jobs: dict[str, Any] = yaml.safe_load(WORKFLOW.read_text(encoding="utf-8"))["jobs"]
    return jobs


def test_every_check_runs_after_another_fails_and_still_fails_the_job() -> None:
    steps = {s["run"]: s for s in _jobs()["checks"]["steps"] if "run" in s}
    assert set(steps) == {
        "pixi run check-files",
        "pixi run lint",
        "pixi run typecheck",
        "pixi run test",
    }
    for name, step in steps.items():
        # !cancelled() replaces the default success(); only a failed set-up skips the step.
        assert step.get("if") == "${{ !cancelled() && steps.pixi.outcome == 'success' }}", name
        assert "continue-on-error" not in step, name


def test_r_job_does_not_wait_for_the_other_checks_and_uses_the_run_token() -> None:
    job = _jobs()["r-tools"]
    assert "needs" not in job
    install = next(s for s in job["steps"] if s.get("run") == "pixi run install-drews")
    # Without a token of its own, R's remotes package uses its built-in one in CI: HTTP 401.
    assert install["env"]["GITHUB_PAT"] == "${{ github.token }}"
    assert yaml.safe_load(WORKFLOW.read_text(encoding="utf-8"))["permissions"] == {
        "contents": "read"
    }
