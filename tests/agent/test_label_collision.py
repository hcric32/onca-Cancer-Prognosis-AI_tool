"""A sample label that also occurs in Onca's own text is refused when the session is set up,
with a remedy that works; the screen itself is not relaxed."""

import dataclasses
import json
from pathlib import Path

import pytest

from onca.agent.audit import AuditLog
from onca.agent.chat import ChatSession
from onca.agent.compare_chat import ComparisonSession, load_chat_comparison
from onca.agent.egress import LABEL_COLLIDES, TUMOUR_LABEL_COLLIDES, EgressBlocked, EgressGate
from onca.agent.model import FakeModel, ModelRequest, text_response
from onca.agent.report import ReportAgent
from tests.agent.support import answer_json, claim, draft_json, make_results_and_bundle
from tests.agent.test_compare_chat import _comparison

COLLIDING = ["R1", "r2", "X1", "v1", "8q", "R9"]


def _gate(tmp_path: Path, *responses: object) -> tuple[EgressGate, FakeModel]:
    fake = FakeModel(list(responses))  # type: ignore[arg-type]
    return EgressGate(fake, AuditLog(tmp_path / "audit")), fake


@pytest.mark.parametrize("label", COLLIDING)
def test_chat_refuses_a_colliding_label_up_front(tmp_path: Path, label: str) -> None:
    results, bundle = make_results_and_bundle(label=label)
    gate, _ = _gate(tmp_path)
    with pytest.raises(EgressBlocked) as info:
        ChatSession(results, gate, bundle=bundle)
    assert str(info.value) == LABEL_COLLIDES
    assert "onca analyse" in LABEL_COLLIDES and "Nothing was sent" in LABEL_COLLIDES


@pytest.mark.parametrize("label", COLLIDING)
def test_report_names_the_remedy(tmp_path: Path, label: str) -> None:
    results, bundle = make_results_and_bundle(label=label)
    gate, fake = _gate(tmp_path)
    with pytest.raises(EgressBlocked) as info:
        ReportAgent(gate).generate(results, bundle)
    assert str(info.value) == LABEL_COLLIDES
    assert fake.requests == []


@pytest.mark.parametrize("label", ["tumour_R1", "region-8q-left", "study7_X1"])
def test_the_remedy_works(tmp_path: Path, label: str) -> None:
    results, bundle = make_results_and_bundle(label=label)
    gate, fake = _gate(
        tmp_path,
        text_response(answer_json(claim("Ploidy {ploidy.ploidy}.", ["r1"]))),
        text_response(draft_json(claim("Ploidy {ploidy.ploidy}.", ["r1"]))),
    )
    ChatSession(results, gate, bundle=bundle).ask("What is the ploidy?")
    ReportAgent(gate).generate(results, bundle)
    assert len(fake.requests) == 2
    assert label.lower() not in json.dumps([r.model_dump() for r in fake.requests]).lower()


def test_a_label_met_later_in_a_chat_names_the_remedy(tmp_path: Path) -> None:
    """The screen is unchanged: the request is still blocked, only the message is useful."""
    results, _ = make_results_and_bundle(label="Q7")
    gate, fake = _gate(tmp_path)
    gate.protect_results(results)
    request = ModelRequest(model="m", system="s", messages=[{"role": "user", "content": "a Q7 b"}])
    with pytest.raises(EgressBlocked) as info:
        gate.send("chat", request)
    assert str(info.value) == LABEL_COLLIDES
    assert fake.requests == []


def test_comparison_labels_that_collide_are_refused_with_their_own_remedy(tmp_path: Path) -> None:
    cf, tumours = load_chat_comparison(_comparison(tmp_path, a="R1", b="R2"))
    gate, _ = _gate(tmp_path)
    with pytest.raises(EgressBlocked) as info:
        ComparisonSession(cf, tumours, gate)
    assert str(info.value) == TUMOUR_LABEL_COLLIDES
    assert "Compare the tumours again" in TUMOUR_LABEL_COLLIDES


def test_comparison_of_a_sample_named_r1_says_to_analyse_again(tmp_path: Path) -> None:
    cf, tumours = load_chat_comparison(_comparison(tmp_path))
    renamed = tumours[0].results.model_copy(update={"sample_label": "R1"})
    gate, _ = _gate(tmp_path)
    with pytest.raises(EgressBlocked) as info:
        ComparisonSession(cf, [dataclasses.replace(tumours[0], results=renamed), tumours[1]], gate)
    assert str(info.value) == LABEL_COLLIDES
    assert "compare" in LABEL_COLLIDES


def test_comparison_with_distinct_labels_chats(tmp_path: Path) -> None:
    cf, tumours = load_chat_comparison(_comparison(tmp_path, a="tumour_R1", b="tumour_R2"))
    gate, fake = _gate(tmp_path, text_response(answer_json(claim("{t.A} vs {t.B}.", ["r1"]))))
    ComparisonSession(cf, tumours, gate).ask("What differs?")
    assert len(fake.requests) == 1
