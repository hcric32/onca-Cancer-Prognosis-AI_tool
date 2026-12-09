"""The browser's subclonal evidence block and figure 9."""

from __future__ import annotations

import html
from pathlib import Path

from fastapi.testclient import TestClient

from onca import subclonal_display as sd
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.results import write_results
from onca.tools.registry import default_tools
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend
from tests.test_subclonal_display import _ev


def _analysis(tmp_path: Path, name: str, **update: object) -> str:
    results, bundle = run_analysis_with_evidence(
        busy_profile(), default_tools(FakeBackend()), cancer_type="BRCA"
    )
    results = results.model_copy(update=update)
    out = tmp_path / "analyses" / name
    out.mkdir(parents=True)
    write_results(results, out / "results.json")
    write_bundle(bundle, out, out / "results.json")
    return name


def _page(client: TestClient, name: str) -> str:
    resp = client.get(f"/analysis/{name}")
    assert resp.status_code == 200, resp.text
    return html.unescape(resp.text)


def test_block_shows_answer_badge_and_footer(ui_client: TestClient, tmp_path: Path) -> None:
    name = _analysis(tmp_path, "t1", subclonal=_ev("yes"), mutations_given=True)
    text = _page(ui_client, name)
    assert "Subclonal evidence (from 3412 SNVs; nrpcc 18)" in text
    assert "Evidence of a subclonal population: yes" in text
    assert "Approximate clonal fraction: 0.62 (±0.15)" in text
    assert sd.FOOTER in text and "Dentro" not in text
    assert 'class="badge">not validated' in text
    charts = ui_client.get(f"/analysis/{name}/charts").json()["specs"]
    assert "fig9" in charts


def test_block_refusal_and_missing(ui_client: TestClient, tmp_path: Path) -> None:
    refused = _ev("not_enough_data", reasons=[sd.REFUSAL_HEADING], snv_ccfs=[])
    name = _analysis(tmp_path, "t2", subclonal=refused, mutations_given=True)
    assert sd.REFUSAL_HEADING in _page(ui_client, name)
    none = _analysis(tmp_path, "t3", subclonal=None, mutations_given=False)
    assert sd.NO_MUTATIONS in _page(ui_client, none)
    old = _analysis(tmp_path, "t4", subclonal=None, mutations_given=None)
    assert sd.NOT_AVAILABLE_OLD in _page(ui_client, old)
