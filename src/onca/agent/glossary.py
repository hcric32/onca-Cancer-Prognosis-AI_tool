"""Curated background entries the model may cite (M1b §5.1). Onca-authored and sourced."""

from __future__ import annotations

import json
from collections.abc import Iterable
from functools import cache
from importlib.resources import files

from pydantic import BaseModel, ConfigDict

from onca.agent.support_talk import support_words


class GlossaryEntry(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str
    term: str
    text: str
    source: str


@cache
def load_glossary() -> tuple[GlossaryEntry, ...]:
    raw = json.loads(files("onca").joinpath("data", "glossary.json").read_text(encoding="utf-8"))
    return tuple(GlossaryEntry.model_validate(e) for e in raw)


def glossary_for_model(entries: Iterable[GlossaryEntry]) -> list[GlossaryEntry]:
    """The entries as they are sent, without a text or source that speaks of support: the model
    may name the entry on the labels (``support_of``), and Onca prints its text."""
    return [
        e.model_copy(
            update={k: "" for k in ("text", "source") if support_words(getattr(e, k)) is not None}
        )
        for e in entries
    ]


def glossary_ids() -> frozenset[str]:
    return frozenset(e.id for e in load_glossary())
