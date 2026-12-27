"""The tool contract every analysis implements (spec §6.2)."""

from __future__ import annotations

import hashlib
import json
import logging
import math
import time
from collections.abc import Mapping, Sequence
from enum import StrEnum
from typing import Any, Protocol, runtime_checkable

from pydantic import BaseModel, Field, SerializerFunctionWrapHandler, model_serializer

from onca import __version__
from onca.errors import BackendUnavailableError, InsufficientDataError, ToolError
from onca.models import ALLELE_SPECIFIC_MIN_FRACTION, InputField, TumourProfile
from onca.precision import display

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


def describe_missing(fields: Sequence[InputField]) -> str:
    """Format missing field remedies with proper English punctuation.

    Examples:
    - [ABSOLUTE_CN] -> "absolute copy-number segments"
    - [ABSOLUTE_CN, PURITY] -> "absolute copy-number segments; and tumour purity..."
    - [A, B, C] -> "...; ...; and ..."

    Args:
        fields: Non-empty sequence of missing InputField values.

    Returns:
        Human-readable description with semicolons between items and "and" before the last.

    Raises:
        ValueError: If fields is empty.
    """
    if not fields:
        raise ValueError("describe_missing requires at least one field")

    remedies = [MISSING_FIELD_REMEDIES[f] for f in fields]

    if len(remedies) == 1:
        return remedies[0]

    return "; ".join(remedies[:-1]) + "; and " + remedies[-1]


def missing_inputs_note(profile: TumourProfile, missing: Sequence[InputField]) -> str:
    """Extra detail for a missing input the profile partly has (empty string otherwise)."""
    if InputField.ALLELE_SPECIFIC_CN in missing and profile.allele_specific_fraction > 0:
        gap = display("fraction", 1.0 - profile.allele_specific_fraction)
        allowed = display("fraction", 1.0 - ALLELE_SPECIFIC_MIN_FRACTION)
        return (
            f" In this file, allele-specific values are missing for {gap} of the "
            f"autosomal genome (at most {allowed} may be missing)."
        )
    return ""


class ToolStatus(StrEnum):
    OK = "ok"
    SKIPPED = "skipped"
    FAILED = "failed"


# QC flag a tool sets when this input lies outside the input its method was validated on; the
# result is then marked not validated even if the tool's method is validated (spec §5).
INPUT_OUTSIDE_VALIDATION = "input_outside_validation"


class ToolOutput(BaseModel):
    data: dict[str, Any]
    summary: str
    qc_flags: list[str] = Field(default_factory=list)
    dependencies: dict[str, str] = Field(default_factory=dict)
    backend: str | None = None
    # Evidence rows and findings (an onca.evidence.model.ToolEvidence). Typed Any so this module
    # never imports onca.evidence; excluded so it is never serialised into results.json.
    evidence: Any = Field(default=None, exclude=True)


class Provenance(BaseModel):
    tool_name: str
    tool_version: str
    citation: str
    backend: str | None
    dependencies: dict[str, str]
    params: dict[str, Param]
    input_sha256: str
    onca_version: str
    runtime_seconds: float


def without_absent(out: dict[str, Any], *keys: str) -> dict[str, Any]:
    """A model's saved fields without those of ``keys`` that are None. An analysis saved before
    the labels existed is written exactly as it was: a saved report is shown only while its
    evidence's hash matches."""
    return {k: v for k, v in out.items() if not (k in keys and v is None)}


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
    # The two labels as shown (onca.validation_wording.result_labels); None when there is no
    # result, or it was saved before the labels replaced "validated" (2026-12-27).
    labels: list[str] | None = None

    @model_serializer(mode="wrap")
    def _without_absent_labels(self, handler: SerializerFunctionWrapHandler) -> dict[str, Any]:
        return without_absent(handler(self), "labels")


class Tool(Protocol):
    name: str
    title: str
    version: str
    citation: str
    requires: frozenset[InputField]

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput: ...


@runtime_checkable
class BackendTool(Protocol):
    """A tool that depends on an optionally installed back-end."""

    def backend_unavailable_reason(self) -> str | None:
        """None when the back-end is installed; otherwise a plain-language remedy."""
        ...


def _reason(exc: BaseException) -> str:
    """The exception's message, or its type name when the message is empty."""
    return str(exc) or type(exc).__name__


def result_id_for(tool: Tool, input_sha256: str, params: Mapping[str, Param]) -> str:
    """Stable identifier: tool name, input hash, tool version and a hash of the params."""
    params_json = json.dumps(dict(params), sort_keys=True, separators=(",", ":"))
    params_hash = hashlib.sha256(params_json.encode()).hexdigest()[:12]
    return f"{tool.name}:{input_sha256[:12]}:{tool.version}:{params_hash}"


class InvalidParamsError(ToolError):
    """Tool parameters are not plain, finite values (str, int, float, bool)."""

    def __init__(self, message: str, names: list[str]) -> None:
        super().__init__(message)
        self.names = names


def validate_params(params: Mapping[str, object]) -> dict[str, Param]:
    """A checked copy of `params`; raises InvalidParamsError naming every bad parameter."""
    clean: dict[str, Param] = {}
    problems: list[str] = []
    rejected_names: list[str] = []
    for key, value in params.items():
        if not isinstance(key, str):
            problems.append(f"parameter name {key!r} is not text")
            rejected_names.append(str(key))
        elif isinstance(value, bool | int | str) or (
            isinstance(value, float) and math.isfinite(value)
        ):
            clean[key] = value
        else:
            problems.append(f"{key} has an unsupported value ({type(value).__name__})")
            rejected_names.append(key)
    if problems:
        raise InvalidParamsError(
            "Invalid tool parameters: " + "; ".join(problems) + ".", rejected_names
        )
    return clean


def execute_tool(
    tool: Tool, profile: TumourProfile, params: Mapping[str, object] | None = None
) -> ToolResult:
    return execute_tool_with_evidence(tool, profile, params)[0]


def execute_tool_with_evidence(
    tool: Tool, profile: TumourProfile, params: Mapping[str, object] | None = None
) -> tuple[ToolResult, Any]:
    """Run one tool; return its result and the ToolEvidence it produced (None if none)."""
    started = time.perf_counter()
    try:
        clean = validate_params(params or {})
    except InvalidParamsError as exc:
        invalid_params_dict: dict[str, str] = {
            "_invalid_params": ",".join(sorted(str(n) for n in exc.names))
        }
        failed = ToolResult(
            result_id=result_id_for(tool, profile.input_sha256, invalid_params_dict),
            tool_name=tool.name,
            title=tool.title,
            status=ToolStatus.FAILED,
            reason=_reason(exc),
            data={},
            summary=None,
            qc_flags=[],
            provenance=Provenance(
                tool_name=tool.name,
                tool_version=tool.version,
                citation=tool.citation,
                backend=None,
                dependencies={},
                params={},
                input_sha256=profile.input_sha256,
                onca_version=__version__,
                runtime_seconds=round(time.perf_counter() - started, 3),
            ),
        )
        return failed, None
    params = clean
    output: ToolOutput | None = None
    status = ToolStatus.OK
    reason: str | None = None

    missing = sorted(tool.requires - profile.available_fields())
    if missing:
        status = ToolStatus.SKIPPED
        reason = (
            "Requires " + describe_missing(missing) + "." + missing_inputs_note(profile, missing)
        )
    else:
        try:
            output = tool.run(profile, params)
        except (InsufficientDataError, BackendUnavailableError) as exc:
            status, reason = ToolStatus.SKIPPED, _reason(exc)
        except ToolError as exc:
            status, reason = ToolStatus.FAILED, _reason(exc)
        except Exception as exc:  # A tool bug must never crash an analysis
            log.exception("Unexpected error in tool %s", tool.name)
            status = ToolStatus.FAILED
            reason = f"Unexpected error in {tool.name}: {type(exc).__name__}"
            if str(exc):
                reason += f": {exc}"

    result = ToolResult(
        result_id=result_id_for(tool, profile.input_sha256, params),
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
            citation=tool.citation,
            backend=output.backend if output else None,
            dependencies=output.dependencies if output else {},
            params=params,
            input_sha256=profile.input_sha256,
            onca_version=__version__,
            runtime_seconds=round(time.perf_counter() - started, 3),
        ),
    )
    return result, (output.evidence if output else None)
