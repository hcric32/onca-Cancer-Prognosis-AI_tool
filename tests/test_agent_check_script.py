"""scripts/agent_check.sh keeps its promises: no paid calls, no excluded tests, no false PASSED.
It runs here with stand-ins for pixi, python, ruff and mypy, so no real test or lint run starts."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parents[1] / "scripts" / "agent_check.sh"
PYTHON_STUB = f"""#!{sys.executable}
import json, os, sys, uuid
keep = ("ANTHROPIC_API_KEY", "ANTHROPIC_BASE_URL", "ONCA_DATA_DIR", "PYTEST_ADDOPTS")
call = {{"args": sys.argv[1:], "env": {{k: os.environ.get(k) for k in keep}}}}
with open(os.path.join(os.environ["CALLS"], uuid.uuid4().hex), "w") as f:
    json.dump(call, f)
codes = json.loads(os.environ["CODES"])
code = max((codes.get(os.path.basename(a), 0) for a in sys.argv[1:]), default=0)
print("SKIPPED [1] a reason" if code == 0 else "", "stub summary", sep="\\n")
sys.exit(code)
"""


class Project:
    def __init__(self, root: Path) -> None:
        self.root = root
        self.calls_dir = root / "calls"
        self.calls_dir.mkdir()
        (root / "scripts").mkdir()
        shutil.copy(SCRIPT, root / "scripts" / SCRIPT.name)
        for folder in ("a", "b"):
            (root / "tests" / folder).mkdir(parents=True)
            for i in range(7):
                (root / "tests" / folder / f"test_{folder}{i}.py").write_text("#" * (i + 1))
        bin_dir = root / "home" / ".pixi" / "bin"
        bin_dir.mkdir(parents=True)
        ok = "#!/bin/sh\nexit 0\n"
        lint = '#!/bin/sh\nexit "${LINT_CODE:-0}"\n'
        for name, text in {"pixi": ok, "python": PYTHON_STUB, "ruff": lint, "mypy": ok}.items():
            (bin_dir / name).write_text(text)
            (bin_dir / name).chmod(0o755)

    def run(
        self, *args: str, codes: dict[str, int] | None = None, **env: str
    ) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            ["bash", str(self.root / "scripts" / SCRIPT.name), *args],
            env={
                "PATH": os.environ["PATH"],
                "HOME": str(self.root / "home"),
                "CALLS": str(self.calls_dir),
                "CODES": json.dumps(codes or {}),
                **env,
            },
            capture_output=True,
            text=True,
            timeout=60,
        )

    def calls(self) -> list[dict]:  # type: ignore[type-arg]
        return [json.loads(p.read_text()) for p in self.calls_dir.iterdir()]


@pytest.fixture
def project(tmp_path: Path) -> Project:
    return Project(tmp_path)


def test_real_keys_data_and_options_never_reach_pytest(project: Project) -> None:
    out = project.run(
        "tests",
        "tests/a/test_a0.py",
        ANTHROPIC_API_KEY="real",
        ANTHROPIC_BASE_URL="https://api.example",
        ONCA_DATA_DIR="/real",
        PYTEST_ADDOPTS="--collect-only",
    )
    assert out.returncode == 0 and "agent_check tests: PASSED" in out.stdout
    (call,) = project.calls()
    assert call["env"]["ANTHROPIC_API_KEY"] == "dummy"
    assert call["env"]["ANTHROPIC_BASE_URL"] == "http://127.0.0.1:9"
    assert call["env"]["ONCA_DATA_DIR"].startswith("/var/tmp/onca-agents/")
    assert call["env"]["PYTEST_ADDOPTS"] is None
    marks = call["args"].index("not r and not reference and not llm")
    assert call["args"][marks - 1] == "-m"


@pytest.mark.parametrize("extra", ["--collect-only", "-m", "--version", "tests/nope.py"])
def test_options_and_missing_paths_are_refused(project: Project, extra: str) -> None:
    out = project.run("tests", "tests/a", extra)
    assert out.returncode == 2 and "PASSED" not in out.stdout
    assert project.calls() == []


def test_many_files_run_once_each_in_groups_in_path_order(project: Project) -> None:
    out = project.run("tests", "tests/a", "tests/b")
    assert out.returncode == 0 and out.stdout.count("SKIPPED [1] a reason") == 6
    groups = [[a for a in c["args"] if a.endswith(".py")] for c in project.calls()]
    assert len(groups) == 6 and all(g == sorted(g) for g in groups)
    files = [f for g in groups for f in g]
    assert len(files) == len(set(files)) == 14


@pytest.mark.parametrize("mode", [["tests", "tests"], ["full"]])
def test_one_failing_group_fails_the_run(project: Project, mode: list[str]) -> None:
    out = project.run(*mode, codes={"test_b3.py": 1})
    assert out.returncode == 1 and "PASSED" not in out.stdout


@pytest.mark.parametrize("mode", ["lint", "full"])
def test_a_lint_problem_fails_the_run(project: Project, mode: str) -> None:
    out = project.run(mode, LINT_CODE="1")
    assert out.returncode == 1 and f"agent_check {mode}: FAILED" in out.stdout


def test_a_group_with_nothing_to_run_is_not_a_failure(project: Project) -> None:
    assert project.run("tests", "tests", codes={"test_a0.py": 5}).returncode == 0


def test_no_tests_at_all_is_a_failure(project: Project) -> None:
    every = {f"test_{f}{i}.py": 5 for f in "ab" for i in range(7)}
    out = project.run("tests", "tests", codes=every)
    assert out.returncode == 1 and "no tests ran" in out.stdout
