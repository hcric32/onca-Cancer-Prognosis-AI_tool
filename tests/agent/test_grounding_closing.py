"""Closing-line labels (wider-chat spec §8) and the comparison evolution check (§5)."""

from dataclasses import replace

import pytest

from onca.agent.grounding import (
    EVOLUTIONARY,
    OVERSTATED,
    Claim,
    GroundingContext,
    check_claim,
    closing_line,
    ground,
)
from onca.agent.summaries import RefStatus, Value
from onca.validation_wording import SUPPLIED, join_labels, varies


def _ctx(**kw: object) -> GroundingContext:
    values = {
        "a": Value(id="a", display="2.10", validated=False, result_id="x", name="Ploidy"),
        "b": Value(id="b", display="40%", validated=False, result_id="x", name="FGA"),
        "c": Value(id="c", display="0.31", validated=True, result_id="x", name="wGII"),
        "t.A": Value(id="t.A", display="primary", validated=True, result_id="", descriptive=True),
    }
    return GroundingContext(
        values=values,
        result_refs=frozenset({"r1"}),
        glossary_ids=frozenset(),
        gene_symbols=frozenset(),
        ref_status={"r1": RefStatus(validated=False, exploratory=False, name="Ploidy result")},
        **kw,  # type: ignore[arg-type]
    )


def _claim(text: str, cites: list[str]) -> Claim:
    return Claim(section="answer", kind="observation", text=text, citations=cites)


def test_per_claim_mode_is_unchanged() -> None:
    rendered, _ = ground([_claim("Ploidy is {a} and FGA is {b}.", ["r1"])], _ctx())
    assert rendered[0].text == "Ploidy is 2.10 and FGA is 40% (not validated)."
    assert rendered[0].unvalidated == []


def test_closing_mode_one_unvalidated_value_stays_inline() -> None:
    rendered, _ = ground([_claim("Ploidy is {a}.", ["a"])], _ctx(labels="closing_line"))
    assert rendered[0].text == "Ploidy is 2.10 (not validated)."
    assert closing_line(rendered) is None


def test_closing_mode_two_unvalidated_values_move_to_closing_line() -> None:
    rendered, _ = ground(
        [_claim("Ploidy is {a} and FGA is {b}.", ["a"])], _ctx(labels="closing_line")
    )
    assert rendered[0].text == "Ploidy is 2.10 and FGA is 40%."
    assert rendered[0].not_validated
    assert closing_line(rendered) == "Not yet validated against a truth set: Ploidy; FGA."


def test_closing_mode_bare_reference_is_never_inline() -> None:
    rendered, _ = ground(
        [_claim("The analysis cannot answer this.", ["r1"])], _ctx(labels="closing_line")
    )
    assert rendered[0].text == "The analysis cannot answer this."
    assert closing_line(rendered) == "Not yet validated against a truth set: Ploidy result."


def test_closing_line_lists_each_name_once_in_order() -> None:
    claims = [
        _claim("Ploidy is {a} and FGA is {b}.", ["a"]),
        _claim("FGA {b} and wGII {c} and ploidy {a}.", ["b"]),
    ]
    rendered, _ = ground(claims, _ctx(labels="closing_line"))
    assert closing_line(rendered) == "Not yet validated against a truth set: Ploidy; FGA."


def test_descriptive_slot_never_counts() -> None:
    rendered, _ = ground([_claim("In {t.A} wGII is {c}.", ["c"])], _ctx(labels="closing_line"))
    assert rendered[0].text == "In primary wGII is 0.31."
    assert closing_line(rendered) is None


def test_evolution_words_removed_only_when_enabled() -> None:
    text = "The gain was acquired in {t.A}."
    kept, _ = ground([_claim(text, ["c"])], _ctx())
    assert len(kept) == 1
    kept, removed = ground([_claim(text, ["c"])], _ctx(evolution_words=True))
    assert kept == [] and removed[0].reason == EVOLUTIONARY


def test_every_listed_evolution_word_is_caught() -> None:
    words = [
        "acquired",
        "gained during",
        "lost during",
        "progression-related",
        "evolved",
        "evolution",
        "clonal",
        "subclonal",
        "ancestral",
        "came from",
        "derived from",
        "seeded",
    ]
    ctx = _ctx(evolution_words=True)
    for w in words:
        _, removed = ground([_claim(f"This {w} {{t.A}}.", ["c"])], ctx)
        assert [r.reason for r in removed] == [EVOLUTIONARY], w


AGREES = join_labels("yes", "agrees (ABSOLUTE)")
DISAGREES = join_labels("yes", "disagrees (ABSOLUTE)")
UNTESTED = join_labels("not recorded", "not tested")


def _labelled(**kw: object) -> GroundingContext:
    """a: disagrees, b: not tested, c: agrees; r1's parts differ."""
    found = {"a": ("Ploidy", DISAGREES), "b": ("FGA", UNTESTED), "c": ("wGII", AGREES)}
    ctx = _ctx(**kw)
    for i, (name, labels) in found.items():
        ctx.values[i] = Value(
            id=i, display="2.10", validated=True, labels=labels, result_id="x", name=name
        )
    ctx.ref_status["r1"] = RefStatus(
        validated=True, labels=varies("measure"), exploratory=False, name="Ploidy result"
    )
    return ctx


def test_labels_are_said_inline_only_without_agreement() -> None:
    rendered, _ = ground(
        [_claim("Ploidy is {a}.", ["a"]), _claim("wGII is {c}.", ["c"])], _labelled()
    )
    assert [r.text for r in rendered] == [
        "Ploidy is 2.10 (independent evidence: disagrees (ABSOLUTE)).",
        "wGII is 2.10.",
    ]


def test_a_label_the_text_already_says_is_not_repeated() -> None:
    text = "Ploidy is {a}, and independent evidence from ABSOLUTE disagrees."
    rendered, _ = ground([_claim(text, ["a"])], _labelled())
    assert rendered[0].text == text.replace("{a}", "2.10")


def test_closing_line_groups_names_under_each_label() -> None:
    claims = [_claim("Ploidy {a}, FGA {b} and wGII {c}.", ["a"])]
    rendered, _ = ground(claims, _labelled(labels="closing_line"))
    assert rendered[0].text == "Ploidy 2.10, FGA 2.10 and wGII 2.10."
    assert closing_line(rendered) == (
        "Independent evidence: disagrees (ABSOLUTE) - Ploidy. "
        "Independent evidence: not tested - FGA."
    )


@pytest.mark.parametrize(
    ("text", "cites"),
    [
        ("Ploidy {a} is validated.", ["a"]),
        ("Ploidy {a} is supported by independent evidence.", ["a"]),
        ("Independent evidence agrees with FGA {b}.", ["b"]),
        ("FGA {b} was calculated correctly.", ["b"]),
        ("Ploidy {a} and wGII {c} are validated.", ["a", "c"]),
        ("This result is validated.", ["r1"]),
    ],
)
def test_claims_beyond_the_labels_are_removed(text: str, cites: list[str]) -> None:
    assert check_claim(_claim(text, cites), _labelled()) == OVERSTATED


@pytest.mark.parametrize(
    ("text", "cites"),
    [
        ("Ploidy {a} is not validated.", ["a"]),
        ("Independent evidence disagrees with ploidy {a}.", ["a"]),
        ("Ploidy {a} was calculated correctly, but independent evidence disagrees.", ["a"]),
        ("Independent evidence agrees with wGII {c}.", ["c", "r1"]),
        ("wGII {c} is supported by independent evidence; ploidy {a} is not.", ["a", "c"]),
    ],
)
def test_claims_the_labels_support_are_kept(text: str, cites: list[str]) -> None:
    assert check_claim(_claim(text, cites), _labelled()) is None


def test_supplied_value_is_not_called_validated() -> None:
    ctx = _labelled()
    ctx.values["a"] = ctx.values["a"].model_copy(update={"labels": SUPPLIED})
    assert check_claim(_claim("Ploidy {a} is validated.", ["a"]), ctx) == OVERSTATED


@pytest.mark.parametrize(
    ("text", "cites"),
    [
        # nothing that carries a label is cited
        ("Ploidy is validated.", ["g1"]),
        ("The ploidy call is supported by independent evidence.", ["fig1"]),
        # a "not" in another sentence excuses nothing
        ("This is not proof. Ploidy {a} is supported by independent evidence.", ["a"]),
        ("FGA {b}: calculated correctly: yes.", ["b"]),
        ("Independent evidence from ABSOLUTE agrees with ploidy {a}.", ["a"]),
        ("Independent evidence (ABSOLUTE) agrees with ploidy {a}.", ["a"]),
        # the right labels, the wrong way round
        ("Only ploidy {a} is supported by independent evidence; wGII {c} is not.", ["a", "c"]),
    ],
)
def test_reviewed_overclaims_are_removed(text: str, cites: list[str]) -> None:
    assert check_claim(_claim(text, cites), _reviewed()) == OVERSTATED


@pytest.mark.parametrize(
    ("text", "cites"),
    [
        (
            "wGII {c} is supported by independent evidence, while ploidy {a} is a supplied value.",
            ["c"],
        ),
        ("FGA {b} is not proven, confirmed or validated.", ["b"]),
        ("For FGA {b}, calculated correctly is not recorded.", ["b"]),
        ("Ploidy {a} is not supported by independent evidence, but wGII {c} is.", ["a", "c"]),
        ("Neither ploidy {a} nor FGA {b} is supported by independent evidence.", ["a", "b"]),
    ],
)
def test_reviewed_true_sentences_are_kept(text: str, cites: list[str]) -> None:
    assert check_claim(_claim(text, cites), _reviewed()) is None


def _reviewed() -> GroundingContext:
    """`_labelled` with a glossary entry and a figure, which carry no label."""
    ctx = _labelled()
    figure = RefStatus(validated=True, exploratory=False, name="Figure 1", unlabelled=True)
    return replace(
        ctx,
        glossary_ids=frozenset({"g1"}),
        result_refs=ctx.result_refs | {"fig1"},
        ref_status={**ctx.ref_status, "fig1": figure},
    )


def test_an_old_label_supports_only_its_own_word() -> None:
    ctx = _ctx()  # wGII {c} was saved as "validated" before the split
    assert check_claim(_claim("wGII {c} is validated.", ["c"]), ctx) is None
    for words in ("supported by independent evidence", "calculated correctly"):
        assert check_claim(_claim(f"wGII {{c}} is {words}.", ["c"]), ctx) == OVERSTATED


def test_one_name_with_two_labels_keeps_both() -> None:
    ctx = _labelled(labels="closing_line")
    ctx.values["x1:a"] = ctx.values["a"].model_copy(update={"id": "x1:a", "labels": SUPPLIED})
    rendered, _ = ground([_claim("Ploidy is {x1:a} instead of {a}.", ["a"])], ctx)
    line = closing_line(rendered)
    assert line is not None and "disagrees (ABSOLUTE) - Ploidy" in line
    assert "Supplied by you - Ploidy" in line
