"""The browser's tumour suppressor ("two-hit") block and its key findings."""

from __future__ import annotations

import html
import re
from pathlib import Path

from fastapi.testclient import TestClient

from onca import two_hit_display as td
from onca.two_hit.model import GeneTwoHit, TwoHitBlock
from tests.test_two_hit_display import _event, _gene, _row
from tests.ui.test_subclonal_block import _analysis

GENE_DETAIL = re.compile(r'<details class="twohit-gene">.*?</details>', re.S)


def _block(*genes: GeneTwoHit, state: str = "with_mutations") -> TwoHitBlock:
    return TwoHitBlock(
        state=state,  # type: ignore[arg-type]
        assay="exome",
        file_reason="no_mutation_file" if state == "without_mutations" else None,
        genes=list(genes),
    )


def _every_answer() -> TwoHitBlock:
    return _block(
        _gene("two_hits", "PTEN", copy_state="deleted", copies_left=0.0),
        _gene("likely", "TP53"),
        _gene("possible", "APC", copy_state="no_copy_lost", events=[_event(), _event()]),
        _gene("uncertain", "ATM", events=[_event(_row(label="uncertain"), counted=False)]),
        _gene("one_hit", "RB1"),
        _gene("no_hit", "NF1", copy_state="no_copy_lost"),
        _gene("cant_tell", "KDM6A", reason="chromosome_x", copy_state="unknown"),
        _gene("cant_tell", "BAP1", reason="copy_number_unknown", copy_state="unknown"),
        _gene("cant_tell", "VHL", reason="copy_number_unknown", copy_state="unknown"),
    )


def _raw(client: TestClient, tmp_path: Path, name: str, block: TwoHitBlock | None) -> str:
    resp = client.get(f"/analysis/{_analysis(tmp_path, name, two_hit=block)}")
    assert resp.status_code == 200, resp.text
    return resp.text


def _section(page: str, section_id: str = "twohit") -> str:
    start = page.index(f'<section id="{section_id}">')
    return page[start : page.index("</section>", start)]


def test_every_answer_group_is_shown(ui_client: TestClient, tmp_path: Path) -> None:
    page = _raw(ui_client, tmp_path, "h1", _every_answer())
    assert page.index('<section id="subclonal">') < page.index('<section id="twohit">')
    assert page.index('<section id="twohit">') < page.index('<section id="findings">')
    raw = _section(page)
    text = html.unescape(raw)
    assert f"<h2>{td.SECTION_HEADING}</h2>" in text
    for line in ("Two hits", "Two hits, likely", "Possible", "Uncertain"):
        assert f"<h3>{line}: 1 gene</h3>" in text
    for line in (
        "One hit: 1 gene",
        "No hit found: 1 gene",
        "Can't tell: 1 gene, on chromosome X, where Onca does not judge the number of hits",
        "Can't tell: 2 genes, copy number or alleles are not known well enough, over the gene or "
        "across the genome",
    ):
        assert f'<details class="twohit-group"><summary>{line}</summary>' in text
    assert not re.search(r"<details[^>]*\sopen", raw)
    # The status sits beside each listed gene; the other answers carry none.
    for gene in ("PTEN", "TP53"):
        assert f'<strong>{gene}</strong> <span class="badge">not validated</span>' in text
    assert raw.count('class="badge"') == 2
    assert "Onca cannot assess diagnosis, prognosis or treatment from this." in text
    assert "style=" not in raw and "<script" not in raw


def test_positions_and_segments_only_in_a_genes_own_details(
    ui_client: TestClient, tmp_path: Path
) -> None:
    raw = _section(_raw(ui_client, tmp_path, "h2", _every_answer()))
    assert "7,670,000" in raw and "seg00012" in raw
    assert len(GENE_DETAIL.findall(raw)) == 9
    outside = GENE_DETAIL.sub("", raw)
    for text in ("7,670,000", "seg00012", "chromosome 17", "GRCh38"):
        assert text not in outside


def test_a_long_list_starts_folded(ui_client: TestClient, tmp_path: Path) -> None:
    genes = [_gene("likely", f"GENE{i}") for i in range(td.FOLD_ABOVE + 1)]
    raw = _section(_raw(ui_client, tmp_path, "h3", _block(*genes)))
    assert '<details class="twohit-group"><summary>Two hits, likely: 26 genes</summary>' in raw
    assert "<strong>GENE25</strong>" in raw


def test_text_from_the_file_is_escaped(ui_client: TestClient, tmp_path: Path) -> None:
    bad = "<img src=x onerror=alert(1)>"
    event = _event(_row(file_symbol=bad, clinvar=bad, protein_change=bad))
    page = _raw(ui_client, tmp_path, "h4", _block(_gene("likely", events=[event])))
    assert "<img" not in page
    assert "&lt;img src=x onerror=alert(1)&gt;" in _section(page)


def test_old_and_not_recomputed_show_one_line(ui_client: TestClient, tmp_path: Path) -> None:
    for name, block, line in (
        ("h5", None, td.NOT_AVAILABLE_OLD),
        ("h6", _block(state="not_recomputed"), td.NOT_RECOMPUTED),
    ):
        page = _raw(ui_client, tmp_path, name, block)
        text = html.unescape(_section(page))
        assert line in text
        assert "o hit found" not in text and "<details" not in text and "<li>" not in text
        assert 'href="#twohit"' not in page


def test_without_a_file_deletions_show_with_the_prompt(
    ui_client: TestClient, tmp_path: Path
) -> None:
    block = _block(
        _gene("two_hits", "PTEN", copy_state="deleted", copies_left=0.0),
        _gene("cant_tell", "RB1", reason="no_mutation_file"),
        state="without_mutations",
    )
    text = html.unescape(_section(_raw(ui_client, tmp_path, "h7", block)))
    assert td.NO_FILE in text and "<h3>Two hits: 1 gene</h3>" in text


def test_key_findings_link_to_the_section(ui_client: TestClient, tmp_path: Path) -> None:
    findings = _section(_raw(ui_client, tmp_path, "h8", _every_answer()), "findings")
    assert (
        '<li id="twohit_two_hits"><a href="#twohit">Two hits: 1 gene</a>: PTEN '
        '<span class="badge">not validated</span></li>' in findings
    )
    assert (
        '<li id="twohit_likely"><a href="#twohit">Two hits, likely: 1 gene</a>: TP53 ' in findings
    )
    none = _raw(ui_client, tmp_path, "h9", _block(_gene("no_hit", copy_state="no_copy_lost")))
    assert "twohit_two_hits" not in none and "twohit_likely" not in none


def test_upload_label_mentions_the_check(ui_client: TestClient) -> None:
    assert (
        "MAF or VCF with read depths; an annotated MAF also checks tumour suppressors"
        in ui_client.get("/analyse").text
    )
