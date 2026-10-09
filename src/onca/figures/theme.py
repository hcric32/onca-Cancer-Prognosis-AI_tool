"""The default look of every figure (figures spec §5). First-pass defaults: the owner will tune
them later, so every visual constant lives here or in an option, never inline in charts.py."""

from __future__ import annotations

# Okabe-Ito colour-blind-safe palette.
DEFAULTS: dict[str, object] = {
    "fig.cn_cap": 8.0,
    "fig.colours.gain": "#d55e00",
    "fig.colours.loss": "#56b4e9",
    "fig.colours.neutral": "#999999",
    "fig.colours.amplification": "#cc79a7",
    "fig.colours.deep_deletion": "#0072b2",
    "fig.colours.loh": "#009e73",
    "fig.genes": "altered",
    "fig.max_gene_labels": 6,
    "fig.chromosomes": "1-22,X",
    "fig.show_allele_track": True,
    "fig.show_reference_lines": True,
    "fig.width": 1200.0,
    "fig.height": 300.0,
    "fig.font_size": 11.0,
    "fig.title": "",
    "fig.png_scale": 2.0,
}

BAND_COLOURS: tuple[str, str] = ("#ffffff", "#f2f2f2")
NOT_CALLED_COLOUR = "#dddddd"
REFERENCE_COLOUR = "#555555"
FONT = "Helvetica, Arial, sans-serif"
SEGMENT_WIDTH = 3.0
REFERENCE_DASH = [4, 4]
ALLELE_TRACK_RATIO = 0.5
CAPPED_MARKER = "triangle-up"
ARM_TILE_SIZE = 26.0
