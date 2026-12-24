"""The sample label as people type it: other separators, joined, reversed, or with a suffix."""

from pathlib import Path

import pytest

from onca.agent.audit import AuditLog
from onca.agent.egress import EgressBlocked, EgressGate
from onca.agent.model import FakeModel
from tests.agent.support import make_results


def _gate(tmp_path: Path, label: str) -> EgressGate:
    gate = EgressGate(FakeModel([]), AuditLog(tmp_path))
    gate.protect_results(make_results(label=label))
    return gate


@pytest.mark.parametrize(
    ("label", "typed"),
    [
        ("Smith_John", "John Smith"),
        ("Smith_John", "Smith John"),
        ("Smith_John", "smith-john"),
        ("Smith_John", "SmithJohn"),
        ("John Smith", "John  Smith"),
        ("John Smith", "Smith, John"),
        ("PT-0042", "PT 0042"),
        ("PT-0042", "pt0042"),
        ("PT-0042", "PT\u20110042"),
        ("PT-0042", "PT\u20130042"),
        ("PT0042", "PT-0042"),
        ("Smith", "smith_primary"),
        ("P-12", "P-12b"),
        ("Müller-01", "MÜLLER 01"),
        ("Smi\u00adth", "Smith"),
    ],
)
def test_label_typed_another_way_is_blocked(tmp_path: Path, label: str, typed: str) -> None:
    with pytest.raises(EgressBlocked, match="sample name"):
        _gate(tmp_path, label).screen_user_text("chat", f"Is {typed} doubled?")


@pytest.mark.parametrize(
    ("label", "text"),
    [
        ("PT-0042", "Is PT 00421 doubled?"),
        ("P-12", "Is P-123 doubled?"),
        ("P-12", "Is 17p 12 Mb long?"),
        ("Smith", "Who are the blacksmiths?"),
        ("S-1", "Is the tumour's 1 copy arm real?"),
        ("primary_tumour", "Is this primary tumour doubled?"),
        ("tumour_1", "Is this tumour 1 of the doubled ones?"),
        ("copy_number", "What is the copy number of MYC?"),
    ],
)
def test_ordinary_questions_still_pass(tmp_path: Path, label: str, text: str) -> None:
    _gate(tmp_path, label).screen_user_text("chat", text)


def test_tumour_label_typed_another_way_is_blocked(tmp_path: Path) -> None:
    gate = EgressGate(FakeModel([]), AuditLog(tmp_path))
    gate.protect_tumour_label("Doe_Jane", ["A", "B"])
    with pytest.raises(EgressBlocked, match="tumour A, tumour B"):
        gate.screen_user_text("chat", "Is Jane Doe doubled?")


@pytest.mark.parametrize(
    "text", ["TCGA AB 1234", "tcga 3C AAAU", "TCGA\u2011AB\u20111234", "TCGA AB-1234"]
)
def test_spaced_tcga_barcode_is_blocked(tmp_path: Path, text: str) -> None:
    with pytest.raises(EgressBlocked, match="TCGA patient barcode"):
        _gate(tmp_path, "synthetic").screen_user_text("chat", f"Look at {text} please")


@pytest.mark.parametrize(
    "text",
    [
        "How does TCGA OV data compare?",
        "Is TCGA OV 1022 tumours?",
        "In TCGA we have what?",
        "Is this like TCGA BRCA tumours?",
    ],
)
def test_tcga_cohort_questions_pass(tmp_path: Path, text: str) -> None:
    _gate(tmp_path, "synthetic").screen_user_text("chat", text)


def test_generic_client_names_do_not_block_ordinary_words(tmp_path: Path) -> None:
    gate = _gate(tmp_path, "synthetic")
    gate.protect_client_names(["segments", "mutations.maf"], ["TUMOR", "NORMAL"])
    gate.screen_user_text("chat", "Do the segments or mutations show a normal or tumor pattern?")
    with pytest.raises(EgressBlocked):
        gate.screen_user_text("chat", "What is in mutations.maf?")


# --- questions the gate must let through, and names it must still stop -------------------------


@pytest.mark.parametrize(
    "text",
    [
        "How common in TCGA is TP53 loss?",
        "How often in TCGA is CDK4 amplified?",
        "Was TCGA in 2018 done on arrays?",
        "Does TCGA do 1000 tumours?",
    ],
)
def test_tcga_questions_are_not_barcodes(tmp_path: Path, text: str) -> None:
    _gate(tmp_path, "synthetic").screen_user_text("chat", text)


@pytest.mark.parametrize("text", ["TCGA IN 8462", "tcga is a3ux", "TCGA-IN-TP53", "TCGA AB TP53"])
def test_barcodes_with_a_word_like_site_code_are_blocked(tmp_path: Path, text: str) -> None:
    with pytest.raises(EgressBlocked, match="TCGA patient barcode"):
        _gate(tmp_path, "synthetic").screen_user_text("chat", f"Look at {text} please")


@pytest.mark.parametrize(
    ("file", "text"),
    [
        ("a.tsv", "Is there a gain on 8q?"),
        ("b.tsv", "What differs in tumour B?"),
        ("my.tumour.seg", "What is in my tumour?"),
        ("TP53.tsv", "Is TP53 lost?"),
        ("8q.tsv", "Why is 8q gained?"),
        ("chr8.tsv", "Show chr8."),
        ("BRCA.tsv", "Compare it with BRCA."),
        ("hg38.seg", "Is this hg38?"),
        ("test.tsv", "Which test was used?"),
    ],
)
def test_ordinary_file_stems_do_not_block_questions(tmp_path: Path, file: str, text: str) -> None:
    gate = _gate(tmp_path, "synthetic")
    gate.protect_client_names([file], [])
    gate.screen_user_text("chat", text)
    with pytest.raises(EgressBlocked, match="input file name"):
        gate.screen_user_text("chat", f"What is in {file}?")


@pytest.mark.parametrize(
    ("file", "text"),
    [
        ("Smith.tsv", "Is Smith doubled?"),
        ("Doe_Jane_segments.tsv", "Is Doe Jane segments doubled?"),
        ("my.Smith.seg", "Is my Smith doubled?"),
        ("patient_0042.tsv", "Is patient 0042 doubled?"),
        ("chr8_Smith.tsv", "Is chr8 Smith gained?"),
        ("patient1961.tsv", "Is patient1961 doubled?"),
    ],
)
def test_distinctive_file_stems_still_block(tmp_path: Path, file: str, text: str) -> None:
    gate = _gate(tmp_path, "synthetic")
    gate.protect_client_names([file], [])
    with pytest.raises(EgressBlocked, match="input file name"):
        gate.screen_user_text("chat", text)
