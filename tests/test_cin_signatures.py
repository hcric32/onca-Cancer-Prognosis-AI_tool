from collections.abc import Sequence

import pytest

from onca.models import TumourProfile
from onca.tools.base import ToolStatus, execute_tool
from onca.tools.cin_signatures import (
    MIN_CN_EVENTS,
    BatchResult,
    CinSignatureTool,
    DrewsBackend,
    count_cn_events,
)
from tests.helpers import busy_profile, uniform_profile


class FakeBackend:
    name = "fake"
    citation = "Fake 2024"
    licence_notice = "test only"

    def __init__(self, exclude: bool = False) -> None:
        self.exclude = exclude

    def quantify_many(self, profiles: Sequence[TumourProfile]) -> BatchResult:
        label = profiles[0].sample_label
        if self.exclude:
            return BatchResult(package_version="0", activities={}, excluded=[label])
        return BatchResult(
            package_version="0",
            activities={label: {"CX1": 0.5, "CX2": 0.1, "CX3": 0.3, "CX4": 0.1}},
            excluded=[],
        )


def test_top_signatures_summarised() -> None:
    r = execute_tool(CinSignatureTool(FakeBackend()), busy_profile())
    assert r.status is ToolStatus.OK
    assert r.data["activities"]["CX1"] == 0.5
    assert r.summary == "Strongest CIN signatures: CX1 (0.50), CX3 (0.30), CX2 (0.10)."
    assert r.provenance.backend == "fake"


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


@pytest.mark.r
def test_drews_backend_end_to_end() -> None:
    r = execute_tool(CinSignatureTool(DrewsBackend()), busy_profile())
    assert r.status is ToolStatus.OK, r.reason
    assert set(r.data["activities"]) == {f"CX{i}" for i in range(1, 18)}
    assert all(v >= 0 for v in r.data["activities"].values())
    assert r.provenance.dependencies["CINSignatureQuantification"] == "1.2.0"
    again = execute_tool(CinSignatureTool(DrewsBackend()), busy_profile())
    assert again.data == r.data
