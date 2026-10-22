"""The shared chat-session builder (browser-UI Task 6): the CLI's set-up without printing."""

from pathlib import Path

import pytest

from onca.agent.audit import AuditLog
from onca.agent.compare_chat import ComparisonSession
from onca.agent.egress import EgressGate
from onca.agent.model import FakeModel
from onca.agent.sessions import SessionError, comparison_session, single_session
from onca.agent.workspace import ChatWorkspace
from onca.results import write_results
from tests.agent.support import make_results
from tests.agent.test_commands import matching_input
from tests.agent.test_compare_reruns import _cli_comparison


def _gate(tmp_path: Path) -> EgressGate:
    return EgressGate(FakeModel([]), AuditLog(tmp_path / "audit"))


def _ws(tmp_path: Path) -> ChatWorkspace:
    return ChatWorkspace(tmp_path / "data", "sess")


def test_single_session_matches_cli_setup(tmp_path: Path) -> None:
    results_path, seg = matching_input(tmp_path)
    gate = _gate(tmp_path)
    setup = single_session(
        results_path, gate, input_file=seg, reference=None, workspace=_ws(tmp_path)
    )
    assert setup.session.can_rerun and setup.rerun_off_reason is None
    for form in (str(results_path), str(results_path.resolve()), str(seg), str(seg.resolve())):
        assert form in gate._identifiers
    assert seg.name in gate._identifiers | gate._label_words
    # No evidence folder next to this results.json: the CLI's note, said once.
    assert setup.evidence_note is not None
    assert setup.evidence_note.startswith("Evidence unavailable: ")
    assert setup.session.evidence_unavailable == "missing"

    other = tmp_path / "other.tsv"
    other.write_text("chromosome\tstart\tend\tlog2\tcn\n1\t1\t1000000\t0\t2\n", encoding="utf-8")
    off = single_session(results_path, _gate(tmp_path), input_file=other, reference=None)
    assert not off.session.can_rerun
    assert off.rerun_off_reason is not None and "checksum differs" in off.rerun_off_reason

    none = single_session(results_path, _gate(tmp_path), input_file=None, reference=None)
    assert not none.session.can_rerun and none.rerun_off_reason is None


def test_comparison_session_letter_keys_and_off_reasons(tmp_path: Path) -> None:
    path, seg_a, _ = _cli_comparison(tmp_path)
    gate = _gate(tmp_path)
    setup = comparison_session(
        path, gate, inputs={"primary": seg_a, "met": seg_a}, workspace=_ws(tmp_path)
    )
    assert isinstance(setup.session, ComparisonSession)
    assert setup.key_line == (
        "Tumours: A = primary, B = met. In questions, call them tumour A, tumour B."
    )
    assert setup.session.can_rerun
    assert len(setup.rerun_off) == 1
    assert setup.rerun_off[0].startswith("Re-runs are off for met: ")
    assert "checksum" in setup.rerun_off[0]
    for form in (str(path), str(path.resolve()), str(seg_a), str(seg_a.resolve())):
        assert form in gate._identifiers

    none = comparison_session(path, _gate(tmp_path), inputs={})
    assert not none.session.can_rerun
    assert none.rerun_off == [
        "Re-runs are off for primary: no --input was given for it.",
        "Re-runs are off for met: no --input was given for it.",
    ]


def test_session_error_on_bad_results(tmp_path: Path) -> None:
    wrong = tmp_path / "report.json"
    wrong.write_text('{"claims": [], "removed": []}', encoding="utf-8")
    with pytest.raises(SessionError) as err:
        single_session(wrong, _gate(tmp_path), input_file=None, reference=None)
    assert str(err.value) == f"This is not an Onca results.json: {wrong}"

    blocked = tmp_path / "results.json"
    write_results(make_results(label="48213"), blocked)
    with pytest.raises(SessionError) as err:
        single_session(blocked, _gate(tmp_path), input_file=None, reference=None)
    assert "Nothing was sent" in str(err.value)
    assert err.value.evidence_note is not None  # printed before the error, as the CLI did

    not_cmp = tmp_path / "comparison.json"
    not_cmp.write_text('{"kind": "onca-comparison"}', encoding="utf-8")
    with pytest.raises(SessionError):
        comparison_session(not_cmp, _gate(tmp_path), inputs={})
