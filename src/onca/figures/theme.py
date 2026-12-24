"""The default look of every figure (figures spec §5). First-pass defaults: the owner will tune
them later, so every visual constant lives here or in an option, never inline in charts.py."""

from __future__ import annotations

from onca.subclonal.evidence import CLONAL_CCF

# Okabe-Ito colour-blind-safe palette.
DEFAULTS: dict[str, object] = {
    "fig.cn_cap": 8.0,
    "fig.colours.gain": "#d55e00",
    "fig.colours.loss": "#56b4e9",
    "fig.colours.neutral": "#999999",
    "fig.colours.amplification": "#cc79a7",
    "fig.colours.deep_deletion": "#0072b2",
    "fig.colours.loh": "#009e73",
    "fig.colours.major_allele": "#444444",
    "fig.colours.minor_allele": "#999999",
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
    "fig.max_tumours": 6,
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
GAP_HEIGHT = 40.0
TITLE_FONT_EXTRA = 3.0  # title size = base font size + this
SMALL_FONT_LESS = 2.0  # axis, reference and capped-value text = base font size - this
ARM_TEXT_FONT_LESS = 3.0  # percentage text inside the arm tiles
CHROMOSOME_LABEL_DY = 2.0
REFERENCE_TEXT_DX = 4.0
REFERENCE_TEXT_DY = -4.0
CAPPED_TEXT_DY = -10.0
# Pixels kept free above the cap line, only when a value is capped, so its marker and true value
# are not clipped at the plot's top edge (the zoomable figure 1 clips its marks).
CAP_HEADROOM = 28.0  # copy-number track: the value, then the chromosome names above it
ALLELE_CAP_HEADROOM = 16.0
SHORT_SEGMENT_WIDTH = 5.0  # a focal segment drawn narrower than this gets a square mark
SHORT_SEGMENT_SHAPE = "square"
SHORT_SEGMENT_SIZE = 36.0
LOH_OPACITY = 0.25
MINOR_ALLELE_DASH = [4, 3]  # the minor allele is dashed so the two allele lines differ in print
ARM_TILE_STROKE = "black"
BORDERLINE_STROKE_WIDTH = 2.5
PLAIN_STROKE_WIDTH = 0.0
CHANGES_MARKER_SHAPE = "diamond"
CHANGES_MARKER_SIZE = 20.0
CHANGES_MARKER_COLOUR = "black"
CHANGES_MARKER_YOFFSET = -ARM_TILE_SIZE / 3
REGIONS_HEIGHT_RATIO = 0.6  # figure 3 height as a share of the base figure height
GENE_TICK_COLOUR = "black"
GENE_NAME_DY = -12.0
GENE_NAME_FONT_LESS = 1.0
REGION_SHADE_OPACITY = 0.15  # regions shaded behind the zoom segments
ZOOM_GENE_TICK_FRACTION = 0.05  # gene tick height as a share of the copy-number cap
ZOOM_GENE_LABEL_FRACTION = 0.08  # gene label start height, same units
ZOOM_GENE_LABEL_ANGLE = 270.0
ZOOM_GENE_LABEL_DX = 6.0
REGION_MIN_MARK = 3.0  # least visible width, in pixels, of a region mark at genome scale
REGION_LABEL_DY = 14.0  # region id sits below its mark
REGION_LABEL_LIMIT = 8  # region ids shown beside a labelled gene, before thinning

EVOLUTION_ROW_HEIGHT = 26.0
EVOLUTION_TABLE_WIDTH = 720.0
EVOLUTION_BAR_WIDTH = 360.0
EVOLUTION_BAR_COLOUR = "#999999"
EVOLUTION_COLUMN_X = (0.0, 120.0, 250.0, 420.0)  # event, versus doubling, status, note
EVOLUTION_BAR_TEXT_DX = 4.0
EVOLUTION_BAR_TITLE_WIDTH = 60  # characters per line of the bar panel's title
EVOLUTION_NOTE_WIDTH = 45  # characters per line in the note column

# Evolution map (figure 6; comparison figure 5). Timing colours are Okabe-Ito hues no other
# figure uses; ambiguous reuses the evolution bar grey; LOH dots use fig.colours.loh.
EVOLUTION_BEFORE_COLOUR = "#e69f00"
EVOLUTION_AFTER_COLOUR = "#0072b2"
EVOLUTION_AMBIGUOUS_COLOUR = EVOLUTION_BAR_COLOUR
EVOLUTION_NO_EVENT_COLOUR = "#f2f2f2"
DEPARTURE_STROKE = "black"
DEPARTURE_STROKE_WIDTH = 2.5
MAP_LOH_MARKER_SHAPE = "circle"
MAP_LOH_MARKER_SIZE = 30.0
MAP_LOH_MARKER_STROKE = "black"  # keeps the dot visible on any tile or custom LOH colour
MAP_LOH_MARKER_STROKE_WIDTH = 1.0
NOT_VALIDATED_OPACITY = 0.45  # tumour-row tile whose timing label is not validated
MAP_LOH_MARKER_YOFFSET = ARM_TILE_SIZE / 3  # below the kind symbol, inside the tile
MAP_TYPE_ROW_HEIGHT = 80.0  # the cancer type's before/after bars
# "n/a" text (4.5:1 on white) for a type-row gain with no stored majority side (figure 6) and for
# an arm that was not called (figure 7); a mark, not a bar, so it cannot be read as a value
NOT_AVAILABLE_COLOUR = "#767676"
NOT_AVAILABLE_TEXT = "n/a"
NOT_AVAILABLE_TEXT_DY = -2.0
MAP_SYMBOL_COLOUR = "black"  # + / minus symbol on light tiles
MAP_SYMBOL_ON_DARK_COLOUR = "white"  # on the full-strength after-doubling tile (#0072b2)

COMPARE_ROW_RATIO = 0.6  # height of each stacked tumour row as a share of fig.height
DIFFERS_MARKER_SHAPE = "circle"
DIFFERS_MARKER_SIZE = 18.0
DIFFERS_MARKER_COLOUR = "black"
REGION_ROW_HEIGHT = 34.0  # one tumour's row in the regions comparison
ONLY_IN_STROKE = "black"
ONLY_IN_STROKE_WIDTH = 2.0
PARTIAL_DASH = [3, 2]
SOLID_DASH = [1, 0]
MIXED_DASH = [1, 3]  # dotted: the region's verdict differs between pairs
UNASSESSED_REGION_COLOUR = NOT_CALLED_COLOUR  # not assessed or not comparable: no verdict
COMPARE_MIN_MARK = 8.0  # least visible width, in pixels, of a region or difference mark
DIFF_CAPPED_TEXT_DY = 10.0  # true-value text for a difference beyond the cap, below the marker

# Figures 7 and 8 (the TCGA type comparison).
TYPE_SHADE_OPACITY = 0.2  # the type's arm gain/loss shares behind the tumour's bars
ARM_BAR_BAND = 0.6  # the tumour's bar is narrower than the type shading behind it
STRIP_HEIGHT = 30.0
STRIP_WIDTH_RATIO = 0.6
STRIP_TICK_COLOUR = "#999999"
STRIP_TICK_OPACITY = 0.35
STRIP_MARK_SIZE = 120.0
STRIP_MARK_SHAPE = "diamond"
STRIP_VALIDATED_COLOUR = "#222222"
STRIP_NOT_VALIDATED_COLOUR = "#999999"

SNV_BIN_WIDTH = 0.05
CLONAL_LINE_AT = CLONAL_CCF
SNV_BAR_COLOUR = "#777777"
CLONAL_LINE_COLOUR = "#222222"
SNV_HEIGHT = 200.0
