"""What can be analysed with the files the user supplied (spec §6.1)."""

from __future__ import annotations

from collections.abc import Sequence

from pydantic import BaseModel

from onca.models import InputField, TumourProfile
from onca.tools.base import BackendTool, Tool, describe_missing, missing_inputs_note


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
        backend_problem = (
            tool.backend_unavailable_reason() if isinstance(tool, BackendTool) else None
        )
        if missing:
            needs = describe_missing(missing)
            message = f"To unlock {tool.title}, provide {needs}." + missing_inputs_note(
                profile, missing
            )
        elif backend_problem is not None:
            message = backend_problem
        else:
            message = f"{tool.title} can run with the files provided."
        items.append(
            CapabilityItem(
                tool_name=tool.name,
                title=tool.title,
                available=not missing and backend_problem is None,
                missing=missing,
                message=message,
            )
        )
    return CapabilityReport(items=items)
