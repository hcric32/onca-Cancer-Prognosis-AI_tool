"""The default tool set for an analysis."""

from __future__ import annotations

from onca.tools.aneuploidy import AneuploidyTool
from onca.tools.base import Tool
from onca.tools.cin_signatures import CinBackend, CinSignatureTool, DrewsBackend
from onca.tools.gene_cn import GeneCnTool
from onca.tools.genome_state import PloidyTool, WgdTool
from onca.tools.loh import LohTool
from onca.tools.wgii import WgiiTool


def default_tools(cin_backend: CinBackend | None = None) -> list[Tool]:
    return [
        PloidyTool(),
        WgdTool(),
        AneuploidyTool(),
        GeneCnTool(),
        LohTool(),
        WgiiTool(),
        CinSignatureTool(cin_backend or DrewsBackend()),
    ]
