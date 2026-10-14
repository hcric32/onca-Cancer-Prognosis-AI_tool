"""Closing-line labels (wider-chat spec §8) and the comparison evolution check (§5)."""

from onca.agent.grounding import (
    EVOLUTIONARY,
    Claim,
    GroundingContext,
    closing_line,
    ground,
)
from onca.agent.summaries import RefStatus, Value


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
