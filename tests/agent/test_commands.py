from pathlib import Path
from typing import Any

import pytest
from typer.testing import CliRunner

from onca.agent import commands
from onca.agent.audit import AuditLog
from onca.agent.egress import EgressGate
from onca.agent.model import FakeModel, ModelError, text_response
from onca.cli import app
from onca.results import write_results
from tests.agent.support import answer_json, claim, draft_json, make_results

runner = CliRunner()


@pytest.fixture
def env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    return tmp_path


def use_fake(monkeypatch: pytest.MonkeyPatch, *responses: str) -> FakeModel:
    fake = FakeModel([text_response(r) for r in responses])
    monkeypatch.setattr(commands, "AnthropicAdapter", lambda: fake)
    return fake


def audit(env: Path) -> AuditLog:
    return AuditLog(env / "data" / "audit")


def test_report_command_writes_report(env: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    results_path = env / "results.json"
    write_results(make_results(), results_path)
    use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"])))
    out = runner.invoke(app, ["report", str(results_path), "--out", str(env / "rep")])
    assert out.exit_code == 0, out.output
    assert "Ploidy is 2.67." in (env / "rep" / "report.md").read_text(encoding="utf-8")
    # A "sent" entry and its response entry.
    assert len(audit(env).entries()) == 2


def test_report_command_reports_model_failure(env: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    results_path = env / "results.json"
    write_results(make_results(), results_path)
    use_fake(monkeypatch, "bad", "bad")
    out = runner.invoke(app, ["report", str(results_path)])
    assert out.exit_code == 1 and "Report not written" in out.output
    assert not (env / "report.md").exists()


def test_report_protects_results_path(env: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    results_path = env / "results.json"
    write_results(make_results(), results_path)
    use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"])))
    seen: list[tuple[str, ...]] = []
    original = EgressGate.protect

    def spy(self: EgressGate, *values: str) -> None:
        seen.append(values)
        original(self, *values)

    monkeypatch.setattr(EgressGate, "protect", spy)
    out = runner.invoke(app, ["report", str(results_path), "--out", str(env / "rep")])
    assert out.exit_code == 0, out.output
    flat = {v for vals in seen for v in vals}
    assert {str(results_path), str(results_path.resolve()), results_path.name} <= flat


def test_report_no_credentials_says_nothing_sent(
    env: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_path = env / "results.json"
    write_results(make_results(), results_path)

    class NoCreds:
        def complete(self, request: Any) -> Any:
            raise ModelError("auth", "No credentials. Nothing was sent.")

    monkeypatch.setattr(commands, "AnthropicAdapter", lambda: NoCreds())
    out = runner.invoke(app, ["report", str(results_path)])
    assert out.exit_code == 1 and "Nothing was sent" in out.output


def test_report_audit_failure_after_send_does_not_claim_nothing_sent(
    env: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_path = env / "results.json"
    write_results(make_results(), results_path)
    use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"])))
    original = AuditLog.record
    calls = {"n": 0}

    def flaky(self: AuditLog, *args: Any, **kwargs: Any) -> Any:
        calls["n"] += 1
        if calls["n"] == 2:
            raise OSError("disk full")
        return original(self, *args, **kwargs)

    monkeypatch.setattr(AuditLog, "record", flaky)
    out = runner.invoke(app, ["report", str(results_path)])
    assert out.exit_code == 1
    assert "was sent" in out.output and "could not be recorded" in out.output
    assert "Nothing was sent" not in out.output


def test_report_audit_failure_before_send_says_nothing_sent(
    env: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_path = env / "results.json"
    write_results(make_results(), results_path)
    fake = use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"])))

    def broken(self: AuditLog, *args: Any, **kwargs: Any) -> Any:
        raise OSError("read-only")

    monkeypatch.setattr(AuditLog, "record", broken)
    out = runner.invoke(app, ["report", str(results_path)])
    assert out.exit_code == 1 and "Nothing was sent" in out.output
    assert fake.requests == []


def test_chat_command_answers_and_blocks(env: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    results_path = env / "results.json"
    write_results(make_results(label="LABEL-XYZ-99"), results_path)
    use_fake(monkeypatch, answer_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"])))
    out = runner.invoke(
        app,
        ["chat", str(results_path)],
        input="What is the ploidy?\nIs LABEL-XYZ-99 odd?\nexit\n",
    )
    assert out.exit_code == 0, out.output
    assert "Ploidy is 2.67." in out.output
    assert "Not sent:" in out.output
    assert "Re-runs are off" in out.output


def test_chat_input_with_wrong_checksum_disables_reruns(env: Path) -> None:
    results = make_results()
    seg = env / "other.tsv"
    seg.write_text("chromosome\tstart\tend\tlog2\tcn\n1\t1\t1000000\t0\t2\n", encoding="utf-8")
    profile, reason = commands.load_matching_profile(seg, results)
    assert profile is None and reason is not None and "checksum" in reason


def test_egress_log_and_show(env: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    entry = audit(env).record("report", "m", "ok", request={"a": 1})
    log = runner.invoke(app, ["egress", "log"])
    assert entry.id in log.output and "report" in log.output
    show = runner.invoke(app, ["egress", "show", entry.id])
    assert show.exit_code == 0 and '"a": 1' in show.output
    missing = runner.invoke(app, ["egress", "show", "nope"])
    assert missing.exit_code == 1


def test_egress_log_marks_unpaired_sent_entry(env: Path) -> None:
    log = audit(env)
    lone = log.record("report", "m", "sent", request={"a": 1})
    paired = log.record("chat", "m", "sent", request={"b": 1})
    log.record("chat", "m", "ok", request_entry=paired.id)
    out = runner.invoke(app, ["egress", "log"])
    lines = {line.split()[0]: line for line in out.output.splitlines() if line.strip()}
    assert "sent (outcome not recorded)" in lines[lone.id]
    assert "outcome not recorded" not in lines[paired.id]


def test_egress_log_warns_about_unreadable_lines(env: Path) -> None:
    log = audit(env)
    log.record("report", "m", "ok")
    with next(log.directory.glob("*.jsonl")).open("ab") as f:
        f.write(b"not json\n")
    out = runner.invoke(app, ["egress", "log"])
    assert "could not be read" in out.output
