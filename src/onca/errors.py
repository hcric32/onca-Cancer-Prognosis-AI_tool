"""Error types. Messages are written for non-expert users."""

from __future__ import annotations


class InputError(Exception):
    """The user's input files cannot be used as supplied."""

    def __init__(self, message: str, problems: list[str] | None = None) -> None:
        super().__init__(message)
        self.problems: list[str] = problems or []


class ReferenceDataError(Exception):
    """The locally built reference cohort is missing or incomplete."""


class ToolError(Exception):
    """A tool could not complete."""


class InsufficientDataError(ToolError):
    """The input is valid but does not contain enough information for this analysis."""


class BackendUnavailableError(ToolError):
    """A tool's optional back-end (e.g. an R package) is not installed; the tool is skipped."""
