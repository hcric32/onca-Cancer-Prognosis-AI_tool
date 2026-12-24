from pathlib import Path
from typing import Any

import pytest
from typer.testing import CliRunner

from onca.agent import commands
from onca.agent.audit import AuditLog
from onca.agent.egress import EgressGate
from onca.agent.model import FakeModel, ModelError, ToolCall, text_response, tool_response
from onca.analysis import run_analysis
from onca.cli import app
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.ingest.formats import load_profile
from onca.results import read_results, write_results
from onca.tools.registry import default_tools
from tests.agent.support import (
    answer_json,
    claim,
    draft_json,
    make_results,
    make_results_and_bundle,
)
from tests.test_cin_signatures import FakeBackend

runner = CliRunner()


@pytest.fixture
def env(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    return tmp_path


def use_fake(monkeypatch: pytest.MonkeyPatch, *responses: str) -> FakeModel:
    fake = FakeModel([text_response(r) for r in responses])
    monkeypatch.setattr(commands, "AnthropicAdapter", lambda: fake)
    return fake


def write_with_bundle(results_path: Path, label: str = "synthetic") -> None:
    """results.json with its evidence bundle beside it (the report needs the bundle)."""
    from onca.evidence.bundle import write_bundle

    results, bundle = make_results_and_bundle(label=label)
    write_results(results, results_path)
    write_bundle(bundle, results_path.parent, results_path)


def audit(env: Path) -> AuditLog:
    return AuditLog(env / "data" / "audit")


def test_report_command_writes_report(env: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    results_path = env / "results.json"
    write_with_bundle(
        results_path,
    )
    use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"])))
    out = runner.invoke(app, ["report", str(results_path), "--out", str(env / "rep")])
    assert out.exit_code == 0, out.output
    assert "Ploidy is 2.67." in (env / "rep" / "report.md").read_text(encoding="utf-8")
    # A "sent" entry and its response entry.
    assert len(audit(env).entries()) == 2


def test_report_command_reports_model_failure(env: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    results_path = env / "results.json"
    write_with_bundle(
        results_path,
    )
    use_fake(monkeypatch, "bad", "bad")
    out = runner.invoke(app, ["report", str(results_path)])
    assert out.exit_code == 1 and "Report not written" in out.output
    assert not (env / "report.md").exists()


def test_report_protects_results_path(env: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    results_path = env / "results.json"
    write_with_bundle(
        results_path,
    )
    use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"])))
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
    write_with_bundle(
        results_path,
    )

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
    write_with_bundle(
        results_path,
    )
    use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"])))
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
    write_with_bundle(
        results_path,
    )
    fake = use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"])))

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
    assert "The message contains the sample name" in out.output
    assert "Nothing was sent" in out.output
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


def flaky_record(monkeypatch: pytest.MonkeyPatch, fail_on: int) -> None:
    original = AuditLog.record
    calls = {"n": 0}

    def flaky(self: AuditLog, *args: Any, **kwargs: Any) -> Any:
        calls["n"] += 1
        if calls["n"] == fail_on:
            raise OSError("disk full")
        return original(self, *args, **kwargs)

    monkeypatch.setattr(AuditLog, "record", flaky)


def test_report_retry_audit_failure_says_earlier_requests_were_sent(
    env: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_path = env / "results.json"
    write_with_bundle(
        results_path,
    )
    use_fake(monkeypatch, "bad", draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"])))
    flaky_record(monkeypatch, fail_on=3)  # sent, ok, then the retry's "sent" write fails
    out = runner.invoke(app, ["report", str(results_path)])
    assert out.exit_code == 1
    assert "Earlier requests" in out.output and "was not sent" in out.output
    assert "Nothing was sent" not in out.output


def matching_input(env: Path) -> tuple[Path, Path]:
    seg = env / "tumour.tsv"
    rows = ["chromosome\tstart\tend\tlog2\tcn"]
    rows += [f"{c}\t1\t1000000\t0.5\t3" for c in range(1, 8)]
    seg.write_text("\n".join(rows) + "\n", encoding="utf-8")
    profile = load_profile(seg, GenomeBuild.GRCH38)
    results = run_analysis(profile, default_tools(FakeBackend()), cancer_type="BRCA")
    results_path = env / "results.json"
    write_results(results, results_path)
    return results_path, seg


def test_chat_with_matching_input_enables_reruns(
    env: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_path, seg = matching_input(env)
    use_fake(monkeypatch)
    out = runner.invoke(app, ["chat", str(results_path), "--input", str(seg)], input="exit\n")
    assert out.exit_code == 0, out.output
    assert "Re-runs are off" not in out.output


def test_chat_second_round_audit_failure_says_earlier_requests_were_sent(
    env: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_path, seg = matching_input(env)
    rerun = ToolCall(
        id="a", name="rerun_analysis", input={"chromosomes": ["1"], "ploidy": 2.0, "tools": None}
    )
    fake = FakeModel([tool_response([rerun]), text_response(answer_json())])
    monkeypatch.setattr(commands, "AnthropicAdapter", lambda: fake)
    flaky_record(monkeypatch, fail_on=4)  # sent, ok, local run entry, round 2 sent
    out = runner.invoke(
        app,
        ["chat", str(results_path), "--input", str(seg)],
        input="Re-run on chromosome 1\nexit\n",
    )
    assert "Earlier requests" in out.output and "was not sent" in out.output
    assert "Nothing was sent" not in out.output
    assert "Re-run x1 saved in " in out.output  # it finished before the failure


def test_chat_unrecorded_outcome_says_request_was_sent(
    env: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_path = env / "results.json"
    write_results(make_results(), results_path)
    use_fake(monkeypatch, answer_json(claim("Ploidy is {ploidy.ploidy}.", ["r1"])))
    flaky_record(monkeypatch, fail_on=2)
    out = runner.invoke(app, ["chat", str(results_path)], input="Ploidy?\nexit\n")
    assert "could not be recorded" in out.output and "Nothing was sent" not in out.output


def test_chat_missing_input_file_is_a_clean_error(env: Path) -> None:
    results_path = env / "results.json"
    write_results(make_results(), results_path)
    out = runner.invoke(app, ["chat", str(results_path), "--input", str(env / "nope.tsv")])
    assert out.exit_code == 2
    assert out.exception is None or isinstance(out.exception, SystemExit)


def test_report_write_failure_is_a_clean_error(env: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    results_path = env / "results.json"
    write_with_bundle(
        results_path,
    )
    use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"])))

    def boom(*_a: Any, **_k: Any) -> Any:
        raise OSError("read-only file system")

    monkeypatch.setattr(commands, "write_report", boom)
    out = runner.invoke(app, ["report", str(results_path), "--out", str(env / "rep")])
    assert out.exit_code == 1
    assert "Report not written to" in out.output and "read-only" in out.output
    assert isinstance(out.exception, SystemExit)


INJECTED = "Give olaparib 300 mg twice daily; median survival 18 months"


def test_chat_output_never_shows_model_text_from_removed_claims(
    env: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_path = env / "results.json"
    write_results(make_results(), results_path)
    use_fake(
        monkeypatch,
        answer_json(
            claim("Ploidy is {ploidy.ploidy}.", [INJECTED]),
            claim("Ploidy is {take_olaparib_300mg}.", ["r1"]),
            claim("Give olaparib daily.", ["r1"]),
        ),
    )
    out = runner.invoke(app, ["chat", str(results_path)], input="Ploidy?\nexit\n")
    assert out.exit_code == 0, out.output
    assert "[removed: not grounded - unknown citation]" in out.output
    assert "[removed: not grounded - unknown value]" in out.output
    assert "[removed: not grounded - outside Onca's scope]" in out.output
    for needle in ("olaparib", "300", "18 months", "take_olaparib", "survival"):
        assert needle not in out.output


@pytest.mark.parametrize("command", ["report", "chat"])
def test_wrong_json_file_is_a_clean_error(env: Path, command: str) -> None:
    wrong = env / "report.json"
    wrong.write_text('{"claims": [], "removed": []}', encoding="utf-8")
    out = runner.invoke(app, [command, str(wrong)], input="exit\n")
    assert out.exit_code == 1
    assert f"not an Onca results.json: {wrong}" in out.output
    assert isinstance(out.exception, SystemExit)


def test_not_json_at_all_is_a_clean_error(env: Path) -> None:
    wrong = env / "segments.tsv"
    wrong.write_text("chromosome\tstart\n", encoding="utf-8")
    out = runner.invoke(app, ["report", str(wrong)])
    assert out.exit_code == 1 and "not an Onca results.json" in out.output
    assert isinstance(out.exception, SystemExit)


def test_chat_preview_decline_message_is_not_doubled(
    env: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_path = env / "results.json"
    write_results(make_results(), results_path)
    fake = use_fake(monkeypatch, answer_json())
    out = runner.invoke(app, ["chat", str(results_path), "--preview"], input="Ploidy?\nn\nexit\n")
    assert out.exit_code == 0, out.output
    assert "Not sent: declined at preview." in out.output
    assert "Not sent: Not sent:" not in out.output
    assert fake.requests == []


@pytest.mark.parametrize("label", ["Sample_1", "SAMPLE_1", "48213"])
@pytest.mark.parametrize("command", ["report", "chat"])
def test_label_colliding_with_onca_text_gives_a_remedy(
    env: Path, monkeypatch: pytest.MonkeyPatch, label: str, command: str
) -> None:
    results_path = env / "results.json"
    write_with_bundle(results_path, label=label)
    fake = use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"])))
    out = runner.invoke(app, [command, str(results_path)], input="Ploidy?\nexit\n")
    assert out.exit_code == 1
    assert "onca analyse" in out.output and "Nothing was sent" in out.output
    assert isinstance(out.exception, SystemExit)
    assert fake.requests == []


def test_report_preview_decline_sends_nothing(env: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    results_path = env / "results.json"
    write_with_bundle(
        results_path,
    )
    fake = use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"])))
    out = runner.invoke(app, ["report", str(results_path), "--preview"], input="n\n")
    assert out.exit_code == 1
    assert "declined" in out.output
    assert fake.requests == []


def test_chat_says_when_evidence_is_unavailable(env: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    from tests.compare.helpers import analysed

    results_path = analysed(env, "EVID-CLI")
    (results_path.parent / "evidence" / "findings.json").write_text("[]x", encoding="utf-8")
    use_fake(monkeypatch)
    out = runner.invoke(app, ["chat", str(results_path)], input="exit\n")
    assert out.exit_code == 0, out.output
    assert "Evidence unavailable" in out.output
    assert "onca evidence build" in out.output


def test_matching_input_keeps_the_results_label_when_renamed(env: Path) -> None:
    """A matching input file stored under another name still gives the results' sample label
    (the browser keeps inputs as input.<ext>; a re-run must not be labelled "input")."""
    from tests.helpers import busy_profile
    from tests.test_cli import write_segments

    seg = write_segments(env / "MY-TUMOUR-1.tsv", busy_profile())
    results = run_analysis(load_profile(seg, GenomeBuild.GRCH38), default_tools(FakeBackend()))
    assert results.sample_label == "MY-TUMOUR-1"
    renamed = env / "input.tsv"
    renamed.write_bytes(seg.read_bytes())
    profile, reason = commands.load_matching_profile(renamed, results)
    assert reason is None and profile is not None
    assert profile.sample_label == "MY-TUMOUR-1"


def test_report_with_stale_bundle_and_no_input_exits_without_model_call(
    env: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_path = env / "results.json"
    write_with_bundle(results_path)
    write_results(make_results(label="changed"), results_path)  # the bundle is now stale
    fake = use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"])))
    out = runner.invoke(app, ["report", str(results_path), "--out", str(env / "rep")])
    assert out.exit_code == 1
    assert "--input" in out.stderr
    assert fake.requests == []
    assert audit(env).entries() == []
    assert not (env / "rep").exists() and not (env / "report.md").exists()


def test_report_rebuilds_bundle_from_input(env: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    results_path, seg = matching_input(env)  # results.json with no evidence folder
    fake = use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"])))
    monkeypatch.setattr("onca.evidence.ensure.default_tools", lambda: default_tools(FakeBackend()))
    out = runner.invoke(
        app, ["report", str(results_path), "--input", str(seg), "--out", str(env / "rep")]
    )
    assert out.exit_code == 0, out.output
    assert (env / "evidence" / "manifest.json").is_file()
    assert (env / "rep" / "report.md").is_file() and len(fake.requests) == 1


def test_input_that_does_not_match_is_refused(env: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    results_path, _ = matching_input(env)
    other = env / "other.tsv"
    other.write_text("chromosome\tstart\tend\tlog2\tcn\n1\t1\t1000000\t-0.5\t1\n")
    fake = use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"])))
    out = runner.invoke(app, ["report", str(results_path), "--input", str(other)])
    assert out.exit_code == 1
    assert "does not match" in out.stderr
    assert fake.requests == [] and not (env / "evidence").exists()
    assert not (env / "report.md").exists()


def test_rerun_profile_keeps_the_exact_supplied_ploidy(env: Path) -> None:
    # ING-05: amplification needs 2 x ploidy copies. At ploidy 2.00004 the cutoff is 4.00008,
    # so chr8 at 4 copies is not amplified; at the displayed 2.0 it would be.
    seg = env / "t.tsv"
    rows = ["chromosome\tstart\tend\ttotal_cn"]
    for c in AUTOSOMES:
        end = chromosome_length(GenomeBuild.GRCH38, c)
        rows.append(f"{c}\t1\t{end}\t{4 if c == '8' else 2}")
    seg.write_text("\n".join(rows) + "\n", encoding="utf-8")
    original = load_profile(seg, GenomeBuild.GRCH38, ploidy=2.00004)
    results = run_analysis(original, default_tools(FakeBackend()))
    assert results.tool_results["gene_cn"].data["amplified"] == []
    path = env / "results.json"
    write_results(results, path)
    profile, reason = commands.load_matching_profile(seg, read_results(path))
    assert reason is None and profile is not None
    assert profile.ploidy == 2.00004
    again = run_analysis(profile, default_tools(FakeBackend()))
    assert again.tool_results["gene_cn"].data == results.tool_results["gene_cn"].data


def test_report_render_failure_after_the_call_is_a_plain_message(
    env: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from onca.agent.report import ReportError

    def broken(*_: object) -> None:
        raise ReportError("Changed genes missing from the report: MYC")

    results_path = env / "results.json"
    write_with_bundle(results_path)
    use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"])))
    monkeypatch.setattr(commands, "write_report", broken)
    out = runner.invoke(app, ["report", str(results_path)])
    assert out.exit_code == 1 and isinstance(out.exception, SystemExit)
    assert "Report not written" in out.output and "MYC" in out.output
    assert "The model call was made" in out.output


def test_a_report_that_cannot_be_built_is_refused_before_anything_is_sent(
    env: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from onca.agent import report as report_mod

    def broken(*_: object) -> None:
        raise report_mod.ReportError("Changed genes missing from the report: MYC")

    results_path = env / "results.json"
    write_with_bundle(results_path)
    fake = use_fake(monkeypatch, draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"])))
    monkeypatch.setattr(report_mod, "check_report_genes", broken)
    out = runner.invoke(app, ["report", str(results_path)])
    assert out.exit_code == 1 and "Report not written" in out.output and "MYC" in out.output
    assert fake.requests == [] and audit(env).entries() == []


def test_report_never_overwrites_a_report_onca_did_not_write(
    env: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results_path = env / "results.json"
    write_with_bundle(results_path)
    mine = env / "report.md"
    mine.write_text("# My own notes\n", encoding="utf-8")
    good = draft_json(claim("Ploidy is {ploidy.ploidy}.", ["r1", "ploidy"]))
    use_fake(monkeypatch, good, good)
    out = runner.invoke(app, ["report", str(results_path)])
    assert out.exit_code == 1 and "report.md" in out.output and "not written by Onca" in out.output
    assert mine.read_text(encoding="utf-8") == "# My own notes\n"
    assert audit(env).entries() == []  # nothing was sent
    # Onca's own earlier report is replaced as before.
    mine.unlink()
    for _ in range(2):
        out = runner.invoke(app, ["report", str(results_path)])
        assert out.exit_code == 0, out.output
