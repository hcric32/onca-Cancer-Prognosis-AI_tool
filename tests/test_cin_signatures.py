import json
import subprocess
from collections.abc import Sequence
from pathlib import Path

import pytest

from onca.capability import assess_capabilities
from onca.models import TumourProfile
from onca.tools import r_runner
from onca.tools.base import ToolStatus, execute_tool
from onca.tools.cin_signatures import (
    DREWS_UNAVAILABLE,
    MIN_CN_EVENTS,
    BatchResult,
    CinSignatureTool,
    DrewsBackend,
    count_cn_events,
)
from onca.tools.genome_state import PloidyTool
from tests.helpers import busy_profile, make_profile, uniform_profile


class FakeBackend:
    name = "fake"
    citation = "Fake 2024"
    licence_notice = "test only"
    unavailable_reason = "The fake package is not installed."

    def __init__(self, exclude: bool = False, installed: bool = True) -> None:
        self.exclude = exclude
        self.installed = installed

    def available(self) -> bool:
        return self.installed

    def quantify_many(self, profiles: Sequence[TumourProfile]) -> BatchResult:
        label = profiles[0].sample_label
        if self.exclude:
            return BatchResult(package_version="0", activities={}, excluded=[label])
        return BatchResult(
            package_version="0",
            activities={label: {"CX1": 0.5, "CX2": 0.1, "CX3": 0.3, "CX4": 0.1}},
            excluded=[],
        )


UNVALIDATED_NOTE = (
    " These signatures have not yet been validated against published TCGA activities "
    "(see docs/validation/concordance-thresholds.md)."
)
ROUNDED_NOTE = " Copy number was supplied as whole numbers, which the method was not designed for."


def test_top_signatures_summarised_with_caveats() -> None:
    r = execute_tool(CinSignatureTool(FakeBackend()), busy_profile())
    assert r.status is ToolStatus.OK
    assert r.data["activities"]["CX1"] == 0.5
    assert r.summary == (
        "Strongest CIN signatures: CX1 (0.50), CX3 (0.30), CX2 (0.10)."
        + ROUNDED_NOTE
        + UNVALIDATED_NOTE
    )
    assert r.qc_flags == ["method_not_validated", "rounded_copy_number_input"]
    assert r.provenance.backend == "fake"


def test_unrounded_input_is_not_flagged_as_rounded() -> None:
    busy = busy_profile()
    first = busy.segments[0]
    fractional = busy.model_copy(
        update={
            "segments": (
                first.model_copy(update={"total_cn": 2.3, "major_cn": 1.3, "minor_cn": 1.0}),
                *busy.segments[1:],
            )
        }
    )
    r = execute_tool(CinSignatureTool(FakeBackend()), fractional)
    assert r.qc_flags == ["method_not_validated"]
    assert r.summary is not None
    assert ROUNDED_NOTE not in r.summary
    assert r.summary.endswith(UNVALIDATED_NOTE)


# Review Focus 5: quiet near-diploid tumour
def test_quiet_tumour_is_skipped_with_explanation() -> None:
    quiet = uniform_profile(1, 1)
    assert count_cn_events(quiet) < MIN_CN_EVENTS
    r = execute_tool(CinSignatureTool(FakeBackend()), quiet)
    assert r.status is ToolStatus.SKIPPED
    assert r.reason is not None and "20" in r.reason


def test_backend_exclusion_is_skipped() -> None:
    r = execute_tool(CinSignatureTool(FakeBackend(exclude=True)), busy_profile())
    assert r.status is ToolStatus.SKIPPED


def test_missing_backend_package_is_skipped_with_remedy() -> None:
    backend = FakeBackend(installed=False)
    r = execute_tool(CinSignatureTool(backend), busy_profile())
    assert r.status is ToolStatus.SKIPPED
    assert r.reason == backend.unavailable_reason


def test_capability_report_marks_missing_backend_unavailable() -> None:
    backend = FakeBackend(installed=False)
    report = assess_capabilities(busy_profile(), [PloidyTool(), CinSignatureTool(backend)])
    assert report.available_tool_names() == {"ploidy"}
    cin = next(i for i in report.items if i.tool_name == "cin_signatures")
    assert cin.message == backend.unavailable_reason
    assert cin.missing == []


def test_drews_unavailable_message_names_licence_and_install_command() -> None:
    assert DrewsBackend.unavailable_reason == DREWS_UNAVAILABLE
    assert "academic, non-commercial licence" in DREWS_UNAVAILABLE
    assert "ONCA_ACCEPT_DREWS_LICENCE=academic pixi run install-drews" in DREWS_UNAVAILABLE


def test_drews_available_false_without_rscript(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(r_runner.shutil, "which", lambda _name: None)
    assert DrewsBackend().available() is False


def test_drews_available_probes_package_once(monkeypatch: pytest.MonkeyPatch) -> None:
    calls: list[list[str]] = []

    def fake_run(cmd: list[str], **_kw: object) -> subprocess.CompletedProcess[str]:
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, returncode=1, stdout="", stderr="")

    monkeypatch.setattr(r_runner.shutil, "which", lambda _name: "/usr/bin/Rscript")
    monkeypatch.setattr(r_runner.subprocess, "run", fake_run)
    backend = DrewsBackend()
    assert backend.available() is False
    assert backend.available() is False
    assert len(calls) == 1  # cached
    assert any("CINSignatureQuantification" in part for part in calls[0])


@pytest.mark.r
def test_drews_backend_available_in_r_environment() -> None:
    assert DrewsBackend().available() is True


@pytest.mark.r
def test_r_script_reports_missing_package_as_json(tmp_path: Path) -> None:
    source = r_runner.r_script("cin_signatures_drews.R").read_text()
    broken = tmp_path / "broken.R"
    broken.write_text(source.replace("CINSignatureQuantification", "OncaNoSuchPackage"))
    seg = tmp_path / "segments.tsv"
    seg.write_text("chromosome\tstart\tend\tsegVal\tsample\n1\t1\t1000\t2\tS\n")
    out = tmp_path / "result.json"
    r_runner.run_rscript(broken, [str(seg), str(out), "hg38"], timeout_s=120)
    payload = json.loads(out.read_text())
    assert "OncaNoSuchPackage" in payload["error"]


@pytest.mark.r
def test_drews_backend_end_to_end() -> None:
    r = execute_tool(CinSignatureTool(DrewsBackend()), busy_profile())
    assert r.status is ToolStatus.OK, r.reason
    assert set(r.data["activities"]) == {f"CX{i}" for i in range(1, 18)}
    assert all(v >= 0 for v in r.data["activities"].values())
    assert r.provenance.dependencies["CINSignatureQuantification"] == "1.2.0"
    again = execute_tool(CinSignatureTool(DrewsBackend()), busy_profile())
    assert again.data == r.data


def test_count_cn_events_uses_autosomes_and_x_only() -> None:
    y_only = make_profile([("Y", i * 1000 + 1, i * 1000 + 500, 0.0, None, None) for i in range(30)])
    assert count_cn_events(y_only) == 0
    x_only = make_profile([("X", i * 1000 + 1, i * 1000 + 500, 1.0, None, None) for i in range(30)])
    assert count_cn_events(x_only) == 30


def test_count_cn_events_fractional_purple_like_values() -> None:
    values = [2.0, 2.49, 1.51, 2.5, 1.5, 3.2, 0.9]
    profile = make_profile(
        [("1", i * 1000 + 1, i * 1000 + 500, v, None, None) for i, v in enumerate(values)]
    )
    # |total_cn - 2| >= 0.5: 2.5, 1.5, 3.2 and 0.9 are events; 2.0, 2.49, 1.51 are not.
    assert count_cn_events(profile) == 4
