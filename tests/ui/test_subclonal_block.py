"""The browser's subclonal evidence block and figure 9."""

from __future__ import annotations

import html
from pathlib import Path

from fastapi.testclient import TestClient

from onca import subclonal_display as sd
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import write_bundle
from onca.results import write_results
from onca.subclonal.evidence import REASON_COLLAPSE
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
    assert "Approximate clonal fraction: 0.62" in text
    assert sd.FOOTER in text
    # The reads-high note and the S1 credit line follow the clonal-fraction line.
    cf = text.index("Approximate clonal fraction: 0.62")
    assert cf < text.index(sd.CLONAL_FRACTION_NOTE) < text.index(sd.CREDIT_LINE)
    assert text.index(sd.CREDIT_LINE) < text.index(sd.FOOTER)
    refused = _ev("not_enough_data", reasons=[REASON_COLLAPSE], snv_ccfs=[])
    page = _page(ui_client, _analysis(tmp_path, "t1r", subclonal=refused, mutations_given=True))
    assert sd.CREDIT_LINE not in page and sd.CLONAL_FRACTION_NOTE not in page
    assert 'class="badge">not validated' in text
    charts = ui_client.get(f"/analysis/{name}/charts").json()["specs"]
    assert "fig9" in charts


def test_block_refusal_and_missing(ui_client: TestClient, tmp_path: Path) -> None:
    refused = _ev("not_enough_data", reasons=[REASON_COLLAPSE], snv_ccfs=[])
    name = _analysis(tmp_path, "t2", subclonal=refused, mutations_given=True)
    page = _page(ui_client, name)
    assert sd.REFUSAL_HEADING in page
    assert REASON_COLLAPSE in page
    none = _analysis(tmp_path, "t3", subclonal=None, mutations_given=False)
    assert sd.NO_MUTATIONS in _page(ui_client, none)
    old = _analysis(tmp_path, "t4", subclonal=None, mutations_given=None)
    assert sd.NOT_AVAILABLE_OLD in _page(ui_client, old)


def test_comparison_page_note_after_table(ui_client: TestClient, tmp_path: Path) -> None:
    from onca.compare.output import build_comparison, comparison_tables, write_comparison
    from onca.compare.tumourset import load_tumour_set
    from onca.params import resolve_compare_params
    from tests.compare.test_subclonal_compare import _tumour

    a = _tumour(tmp_path / "src", "A", subclonal=_ev("yes"), given=True)
    b = _tumour(tmp_path / "src", "B", subclonal=None, given=False)
    ts = load_tumour_set([("A", a), ("B", b)], None, False)
    cf = build_comparison(ts, resolve_compare_params({}))
    write_comparison(cf, comparison_tables(cf, ts), tmp_path / "comparisons" / "ab")
    resp = ui_client.get("/comparison/ab")
    assert resp.status_code == 200, resp.text
    page = html.unescape(resp.text)
    table_end = page.index("</table>", page.index("subclonal-table"))
    after = page[table_end : page.index("</section>", table_end)]
    assert after.index(sd.CLONAL_FRACTION_NOTE) < after.index(sd.CREDIT_LINE)


def test_comparison_page_shows_refusal_reasons(ui_client: TestClient, tmp_path: Path) -> None:
    from onca.compare.output import build_comparison, comparison_tables, write_comparison
    from onca.compare.tumourset import load_tumour_set
    from onca.params import resolve_compare_params
    from tests.compare.test_subclonal_compare import _tumour

    refused = _ev("not_enough_data", reasons=[REASON_COLLAPSE], snv_ccfs=[])
    a = _tumour(tmp_path / "src", "A", subclonal=refused, given=True)
    b = _tumour(tmp_path / "src", "B", subclonal=_ev("yes"), given=True)
    ts = load_tumour_set([("A", a), ("B", b)], None, False)
    cf = build_comparison(ts, resolve_compare_params({}))
    write_comparison(cf, comparison_tables(cf, ts), tmp_path / "comparisons" / "ar")
    page = html.unescape(ui_client.get("/comparison/ar").text)
    start = page.index("subclonal-table")
    table = page[start : page.index("</table>", start)]
    assert REASON_COLLAPSE in table
    assert "Status (presence)" in table


def test_block_shows_the_low_overlap_caution(ui_client: TestClient, tmp_path: Path) -> None:
    flagged = ["low_snv_overlap"]
    yes = _analysis(tmp_path, "t8", subclonal=_ev("yes", qc_flags=flagged), mutations_given=True)
    refused = _ev("not_enough_data", reasons=[REASON_COLLAPSE], snv_ccfs=[], qc_flags=flagged)
    no_answer = _analysis(tmp_path, "t9", subclonal=refused, mutations_given=True)
    plain = _analysis(tmp_path, "t10", subclonal=_ev("yes"), mutations_given=True)
    assert sd.LOW_OVERLAP in _page(ui_client, yes)
    assert sd.LOW_OVERLAP in _page(ui_client, no_answer)
    assert sd.LOW_OVERLAP not in _page(ui_client, plain)
