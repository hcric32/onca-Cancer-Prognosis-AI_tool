"""The tool contract every analysis implements (spec §6.2)."""

from __future__ import annotations

import logging
import time
from collections.abc import Mapping
from enum import StrEnum
from typing import Any, Protocol

from pydantic import BaseModel, Field

from onca import __version__
from onca.errors import InsufficientDataError, ToolError
from onca.models import InputField, TumourProfile

log = logging.getLogger(__name__)

Param = str | int | float | bool

MISSING_FIELD_REMEDIES: dict[InputField, str] = {
    InputField.ABSOLUTE_CN: "absolute copy-number segments",
    InputField.ALLELE_SPECIFIC_CN: (
        "allele-specific copy number (major/minor alleles), e.g. from ASCAT, FACETS, PURPLE, "
        "or `cnvkit.py call` run with a VCF of heterozygous SNPs"
    ),
    InputField.PURITY: "tumour purity (from your copy-number caller or a pathology estimate)",
}


class ToolStatus(StrEnum):
    OK = "ok"
    SKIPPED = "skipped"
    FAILED = "failed"


class ToolOutput(BaseModel):
    data: dict[str, Any]
    summary: str
    qc_flags: list[str] = Field(default_factory=list)
    dependencies: dict[str, str] = Field(default_factory=dict)
    backend: str | None = None


class Provenance(BaseModel):
    tool_name: str
    tool_version: str
    backend: str | None
    dependencies: dict[str, str]
    params: dict[str, Param]
    input_sha256: str
    onca_version: str
    runtime_seconds: float


class ToolResult(BaseModel):
    result_id: str
    tool_name: str
    title: str
    status: ToolStatus
    reason: str | None
    data: dict[str, Any]
    summary: str | None
    qc_flags: list[str]
    provenance: Provenance


class Tool(Protocol):
    name: str
    title: str
    version: str
    citation: str
    requires: frozenset[InputField]

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput: ...


def execute_tool(
    tool: Tool, profile: TumourProfile, params: Mapping[str, Param] | None = None
) -> ToolResult:
    params = dict(params or {})
    started = time.perf_counter()
    output: ToolOutput | None = None
    status = ToolStatus.OK
    reason: str | None = None

    missing = sorted(tool.requires - profile.available_fields())
    if missing:
        status = ToolStatus.SKIPPED
        reason = "Requires " + "; ".join(MISSING_FIELD_REMEDIES[f] for f in missing) + "."
    else:
        try:
            output = tool.run(profile, params)
        except InsufficientDataError as exc:
            status, reason = ToolStatus.SKIPPED, str(exc)
        except ToolError as exc:
            status, reason = ToolStatus.FAILED, str(exc)
        except Exception as exc:  # A tool bug must never crash an analysis
            log.exception("Unexpected error in tool %s", tool.name)
            status = ToolStatus.FAILED
            reason = f"Unexpected error in {tool.name}: {type(exc).__name__}: {exc}"

    return ToolResult(
        result_id=f"{tool.name}:{profile.input_sha256[:12]}",
        tool_name=tool.name,
        title=tool.title,
        status=status,
        reason=reason,
        data=output.data if output else {},
        summary=output.summary if output else None,
        qc_flags=output.qc_flags if output else [],
        provenance=Provenance(
            tool_name=tool.name,
            tool_version=tool.version,
            backend=output.backend if output else None,
            dependencies=output.dependencies if output else {},
            params=params,
            input_sha256=profile.input_sha256,
            onca_version=__version__,
            runtime_seconds=round(time.perf_counter() - started, 3),
        ),
    )
