"""The default tool set for an analysis."""

from __future__ import annotations

from onca.tools.base import Tool
from onca.tools.cin_signatures import CinBackend, CinSignatureTool, DrewsBackend
from onca.tools.genome_state import PloidyTool, WgdTool


def default_tools(cin_backend: CinBackend | None = None) -> list[Tool]:
    return [PloidyTool(), WgdTool(), CinSignatureTool(cin_backend or DrewsBackend())]
