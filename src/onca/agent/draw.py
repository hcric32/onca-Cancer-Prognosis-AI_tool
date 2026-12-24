"""The chat draw tool: figures for one tumour, written to the session folder (4b).

onca.figures is imported inside the functions that draw, never at module level: the agent
package must not depend on figure code, and nothing here sends figure content to the model.
"""

from __future__ import annotations

import contextlib
import difflib
import shutil
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict

from onca.agent.model import ToolSpec

FIGURES = ("fig1", "fig2", "fig3", "fig4")


class StyleItem(BaseModel):
    model_config = ConfigDict(extra="forbid")

    option: str
    value: str


class DrawArgs(BaseModel):
    model_config = ConfigDict(extra="forbid")

    figure: Literal["all", "fig1", "fig2", "fig3", "fig4"]
    tumour: str | None = None
    run: str | None = None
    zoom: str | None = None
    style: list[StyleItem] | None = None


class DrawOut(BaseModel):
    model_config = ConfigDict(extra="forbid")

    ref: str
    figures: list[str]
    tumour: str | None
    run: str | None
    zoom: str | None
    options: dict[str, str]
    opened: bool


class DrawRefused(Exception):
    """The draw request cannot be met; the message is Onca text safe to send to the model."""


def option_text(value: object) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, tuple):
        return ",".join(str(v) for v in value)
    return str(value)


def style_options(items: list[StyleItem]) -> dict[str, object]:
    """The figure options the model set, coerced; every problem is reported at once."""
    from onca.figures.options import OPTIONS, OptionError, resolve_options

    overrides: dict[str, object] = {i.option: i.value for i in items}
    try:
        resolved = resolve_options({}, overrides)
    except OptionError as exc:
        problems: list[str] = []
        for key in overrides:
            if key not in OPTIONS:
                near = difflib.get_close_matches(key, list(OPTIONS), n=3, cutoff=0.4)
                hint = f" Nearest options: {', '.join(near)}." if near else ""
                problems.append(f"{key} is not a figure option.{hint}")
        problems += [p for p in exc.problems if "is not a figure option" not in p]
        raise DrawRefused(" ".join(problems)) from exc
    return {k: resolved[k] for k in overrides}


FIG4_NEEDS_ZOOM = "fig4 is the zoom figure; give a zoom (chr8 or region:<id>)."


def require_zoom_for_fig4(figure: str, zoom: str | None) -> None:
    """A single tumour's fig4 is the zoom figure: refuse it without a zoom."""
    if figure == "fig4" and zoom is None:
        raise DrawRefused(FIG4_NEEDS_ZOOM)


def _finish_export(
    folder: Path,
    written_files: list[str],
    failed: list[str],
    notes: list[str] | None,
    drawn: list[str] | None,
) -> Path:
    """What a draw does after the export: note failures locally, list the charts written,
    and refuse (removing the folder this draw made) when none was; else return index.html."""
    if notes is not None:
        notes.extend(f"Figure export failed: {f}" for f in failed)
    written = [n for n in FIGURES if f"{n}.svg" in written_files]
    if not written:
        # The folder is new (next_figure_dir picks a name that is free): nothing refers to it.
        shutil.rmtree(folder, ignore_errors=True)
        with contextlib.suppress(OSError):
            folder.parent.rmdir()  # the session's figures/ folder, only if now empty
        raise DrawRefused("The figure could not be drawn (export).")
    if drawn is not None:
        drawn.extend(written)
    return folder / "index.html"


def draw_single(
    results_path: Path,
    figure: str,
    zoom: str | None,
    style: dict[str, object],
    folder: Path,
    notes: list[str] | None = None,
    drawn: list[str] | None = None,
) -> Path:
    """Draw one tumour's figures into `folder` (svg only) and return its index.html."""
    from onca.figures.data import (
        FigureError,
        figure_tables,
        load_figure_input,
        parse_zoom,
        zoom_window,
        zoom_words,
    )
    from onca.figures.options import OptionError, resolve_options
    from onca.figures.render import write_figures

    require_zoom_for_fig4(figure, zoom)
    try:
        opts = resolve_options({}, style)
    except OptionError as exc:
        raise DrawRefused(" ".join(exc.problems)) from exc
    try:
        inp = load_figure_input(results_path)
        window = zoom_window(inp, parse_zoom(zoom_words(zoom))) if zoom is not None else None
        tables = figure_tables(inp, opts, window)
    except FigureError as exc:
        if exc.kind == "zoom":
            raise DrawRefused(str(exc)) from exc
        if notes is not None:
            notes.append(f"Figure not drawn ({exc.kind}): {exc}")
        raise DrawRefused(f"The figure could not be drawn ({exc.kind}).") from exc
    only = None if figure == "all" else {figure}
    report = write_figures(tables, opts, results_path, ("svg",), folder=folder, only=only)
    return _finish_export(folder, report.written, report.failed, notes, drawn)


def draw_comparison(
    comparison_path: Path,
    figure: str,
    zoom: str | None,
    style: dict[str, object],
    folder: Path,
    notes: list[str] | None = None,
    drawn: list[str] | None = None,
) -> Path:
    """Draw a comparison's figures into `folder` (svg only) and return its index.html."""
    from onca.figures.compare_data import (
        comparison_chromosome,
        comparison_tables,
        load_comparison_input,
    )
    from onca.figures.data import FigureError
    from onca.figures.options import OptionError, resolve_options
    from onca.figures.render import write_comparison_figures

    overrides = dict(style)
    try:
        if zoom is not None:
            overrides["fig.chromosomes"] = comparison_chromosome(zoom)
    except FigureError as exc:  # kind "zoom": Onca text with no label or path
        raise DrawRefused(str(exc)) from exc
    try:
        opts = resolve_options({}, overrides)
    except OptionError as exc:
        raise DrawRefused(" ".join(exc.problems)) from exc
    try:
        tables = comparison_tables(load_comparison_input(comparison_path, opts), opts)
    except FigureError as exc:
        if notes is not None:
            notes.append(f"Figure not drawn ({exc.kind}): {exc}")
        raise DrawRefused(f"The figure could not be drawn ({exc.kind}).") from exc
    if figure == "fig4" and not tables.difference:
        raise DrawRefused("This comparison has no difference track (fig4).")
    only = None if figure == "all" else {figure}
    report = write_comparison_figures(
        tables, opts, comparison_path, ("svg",), folder=folder, only=only
    )
    return _finish_export(folder, report.written, report.failed, notes, drawn)


def draw_tool_spec(tumours: list[str] | None, reruns: bool) -> ToolSpec:
    tumour: dict[str, Any] = (
        {"type": "null"}
        if tumours is None
        else {"anyOf": [{"type": "string", "enum": tumours}, {"type": "null"}]}
    )
    run: dict[str, Any] = (
        {"anyOf": [{"type": "string"}, {"type": "null"}]}  # the name is checked when called
        if reruns
        else {"type": "null"}
    )
    return ToolSpec(
        name="draw",
        description=(
            "Draw figures into a folder on the scientist's machine and open them in their "
            "browser; you never see the images. fig1 genome-wide copy number, fig2 chromosome "
            "arm calls, fig3 amplified and deleted regions, fig4 the zoom figure (needs zoom: "
            "chr8 or region:<id>) or, for a comparison, the difference track. figure 'all' "
            "draws every figure that applies. Set run to a re-run's name (x1, ...) to draw that "
            "re-run; null for the original. style is a list of figure options, using the keys "
            "listed by `onca figures options` (for example fig.cn_cap, fig.colours.gain)."
        ),
        input_schema={
            "type": "object",
            "properties": {
                "figure": {"type": "string", "enum": ["all", *FIGURES]},
                "tumour": tumour,
                "run": run,
                "zoom": {"anyOf": [{"type": "string"}, {"type": "null"}]},
                "style": {
                    "anyOf": [
                        {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "option": {"type": "string"},
                                    "value": {"type": "string"},
                                },
                                "required": ["option", "value"],
                                "additionalProperties": False,
                            },
                        },
                        {"type": "null"},
                    ]
                },
            },
            "required": ["figure", "tumour", "run", "zoom", "style"],
            "additionalProperties": False,
        },
    )
