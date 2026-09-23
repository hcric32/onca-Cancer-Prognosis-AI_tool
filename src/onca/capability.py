"""What can be analysed with the files the user supplied (spec §6.1)."""

from __future__ import annotations

from collections.abc import Sequence

from pydantic import BaseModel

from onca.models import InputField, TumourProfile
from onca.tools.base import MISSING_FIELD_REMEDIES, Tool


class CapabilityItem(BaseModel):
    tool_name: str
    title: str
    available: bool
    missing: list[InputField]
    message: str


class CapabilityReport(BaseModel):
    items: list[CapabilityItem]

    def available_tool_names(self) -> set[str]:
        return {i.tool_name for i in self.items if i.available}


def assess_capabilities(profile: TumourProfile, tools: Sequence[Tool]) -> CapabilityReport:
    have = profile.available_fields()
    items: list[CapabilityItem] = []
    for tool in tools:
        missing = sorted(tool.requires - have)
        if missing:
            needs = "; and ".join(MISSING_FIELD_REMEDIES[f] for f in missing)
            message = f"To unlock {tool.title}, provide {needs}."
        else:
            message = f"{tool.title} can run with the files provided."
        items.append(
            CapabilityItem(
                tool_name=tool.name,
                title=tool.title,
                available=not missing,
                missing=missing,
                message=message,
            )
        )
    return CapabilityReport(items=items)
