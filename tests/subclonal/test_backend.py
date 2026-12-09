from __future__ import annotations

import subprocess
from typing import Any

import numpy as np
import pandas as pd
import pytest

from onca.errors import ToolError
from onca.subclonal import backend
from onca.subclonal.backend import pyclone_available, run_pyclone
from onca.subclonal.convert import join_segments
from onca.subclonal.evidence import compute_subclonal
from tests.subclonal.helpers import mutations, profile


def test_backend_missing_and_failing(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(backend.shutil, "which", lambda name: None)
    assert pyclone_available() is False
    out = compute_subclonal(profile(), mutations(150), 2.0, None, "wgs")
    assert out.answer == "not_enough_data"
    assert out.reasons == ["PyClone-VI is not installed, so this was not run."]

    monkeypatch.setattr(backend.shutil, "which", lambda name: "/usr/bin/pyclone-vi")

    def failing(cmd: list[str], **kw: Any) -> subprocess.CompletedProcess[str]:
        return subprocess.CompletedProcess(cmd, 1, "", "Traceback...\nValueError: bad input\n")

    monkeypatch.setattr(backend.subprocess, "run", failing)
    out = compute_subclonal(profile(), mutations(150), 2.0, None, "wgs")
    assert out.answer == "not_enough_data"
    assert out.reasons == ["The fit failed: ValueError: bad input"]


def test_timeout_is_a_tool_error(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(backend.shutil, "which", lambda name: "/usr/bin/pyclone-vi")

    def slow(cmd: list[str], **kw: Any) -> subprocess.CompletedProcess[str]:
        raise subprocess.TimeoutExpired(cmd, 1)

    monkeypatch.setattr(backend.subprocess, "run", slow)
    with pytest.raises(ToolError, match="timed out"):
        run_pyclone(pd.DataFrame(columns=backend.PYCLONE_COLUMNS), timeout_s=1)
    out = compute_subclonal(profile(), mutations(150), 2.0, None, "wgs")
    assert out.reasons[0].startswith("The fit failed: timed out")


@pytest.mark.skipif(not pyclone_available(), reason="pyclone-vi is not installed")
def test_real_pyclone_small() -> None:
    from onca.ingest.mutations import SNV, MutationSet

    rng = np.random.default_rng(1)
    snvs = []
    for i in range(300):
        ccf = 1.0 if i < 200 else 0.4
        depth = 200
        p = ccf * 0.5 / 2.0  # purity 0.5, CN 2, one copy: VAF = ccf * purity / 2
        alt = max(1, int(rng.binomial(depth, p)))
        snvs.append(
            SNV(chromosome="1", position=1000 + i, ref="A", alt="C",
                ref_count=depth - alt, alt_count=alt)
        )  # fmt: skip
    ms = MutationSet(
        snvs=tuple(snvs), source_format="maf", sample="t", input_sha256="0" * 64, notes=()
    )
    table, _ = join_segments(ms, profile())
    assert len(table) == 300
    out = compute_subclonal(profile(), ms, 2.0, None, "wgs")
    assert out.answer == "yes", out.reasons
    assert out.pyclone_version is not None
