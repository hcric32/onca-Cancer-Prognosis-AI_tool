"""Curated background entries the model may cite (M1b §5.1). Onca-authored and sourced."""

from __future__ import annotations

import json
from functools import cache
from importlib.resources import files

from pydantic import BaseModel, ConfigDict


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


def glossary_ids() -> frozenset[str]:
    return frozenset(e.id for e in load_glossary())
