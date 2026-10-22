"""Typed figure options (figures spec §5). They change how a figure looks, never what was
called, so they never mark a result as custom or outside validated settings."""

from __future__ import annotations

import difflib
import re
import tomllib
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

from onca.figures.theme import DEFAULTS
from onca.genome import AUTOSOMES

OptionKind = Literal["number", "integer", "colour", "choice", "flag", "text", "chromosomes"]
Options = dict[str, object]
PLOTTABLE: tuple[str, ...] = (*AUTOSOMES, "X")
_COLOUR = re.compile(r"^#[0-9a-fA-F]{6}$")
_TEXT_MAX = 120


class OptionError(Exception):
    def __init__(self, problems: list[str]) -> None:
        super().__init__("; ".join(problems))
        self.problems = problems


@dataclass(frozen=True)
class OptionSpec:
    key: str
    kind: OptionKind
    meaning: str
    minimum: float | None = None
    maximum: float | None = None
    choices: tuple[str, ...] = ()


def _o(key: str, kind: OptionKind, meaning: str, **kw: object) -> OptionSpec:
    return OptionSpec(key, kind, meaning, **kw)  # type: ignore[arg-type]


OPTIONS: dict[str, OptionSpec] = {
    s.key: s
    for s in (
        _o(
            "fig.cn_cap",
            "number",
            "copy number at which the axis is capped (higher values are "
            "drawn at the cap and labelled with their true value)",
            minimum=2,
            maximum=50,
        ),
        _o("fig.colours.gain", "colour", "colour of gained segments"),
        _o("fig.colours.loss", "colour", "colour of lost segments"),
        _o("fig.colours.neutral", "colour", "colour of segments at the baseline"),
        _o("fig.colours.amplification", "colour", "colour of amplified segments and regions"),
        _o("fig.colours.deep_deletion", "colour", "colour of deep-deleted segments and regions"),
        _o("fig.colours.loh", "colour", "colour marking loss of heterozygosity"),
        _o("fig.colours.major_allele", "colour", "colour of the major-allele line"),
        _o("fig.colours.minor_allele", "colour", "colour of the minor-allele line (dashed)"),
        _o(
            "fig.genes",
            "choice",
            "which panel genes are labelled",
            choices=("altered", "amplified", "deleted", "changed", "none"),
        ),
        _o(
            "fig.max_gene_labels",
            "integer",
            "most gene labels per chromosome (the rest are listed in hover text and notes.txt)",
            minimum=0,
            maximum=50,
        ),
        _o("fig.chromosomes", "chromosomes", "chromosomes to draw, e.g. 1-22,X or 8,11,17"),
        _o("fig.show_allele_track", "flag", "draw the major/minor copy-number track"),
        _o("fig.show_reference_lines", "flag", "draw baseline and cutoff lines"),
        _o("fig.width", "number", "figure width in pixels", minimum=300, maximum=4000),
        _o("fig.height", "number", "main track height in pixels", minimum=100, maximum=2000),
        _o("fig.font_size", "number", "font size in points", minimum=6, maximum=32),
        _o("fig.title", "text", "title text (empty: Onca writes one)"),
        _o("fig.png_scale", "number", "PNG resolution multiplier", minimum=1, maximum=8),
        _o(
            "fig.max_tumours",
            "integer",
            "most tumours drawn in a stacked comparison figure",
            minimum=2,
            maximum=12,
        ),
    )
}


def parse_chromosomes(text: str) -> tuple[str, ...]:
    wanted: set[str] = set()
    for part in (p.strip() for p in text.split(",")):
        name = part.removeprefix("chr").upper() if part.lower().startswith("chr") else part.upper()
        if "-" in name:
            lo, _, hi = name.partition("-")
            if not (lo.isdigit() and hi.isdigit()) or not 1 <= int(lo) <= int(hi) <= 22:
                raise ValueError(f"{part!r} is not a chromosome range within 1-22")
            wanted.update(str(i) for i in range(int(lo), int(hi) + 1))
        elif name in PLOTTABLE:
            wanted.add(name)
        else:
            raise ValueError(f"{part!r} is not a chromosome (use 1-22 and X)")
    return tuple(c for c in PLOTTABLE if c in wanted)


def _coerce(spec: OptionSpec, raw: object) -> object:
    k = spec.kind
    if k in ("number", "integer"):
        try:
            x = float(raw)  # type: ignore[arg-type]
        except (TypeError, ValueError, OverflowError):
            raise ValueError(f"{spec.key} must be a number") from None
        if isinstance(raw, bool) or x != x or x in (float("inf"), float("-inf")):
            raise ValueError(f"{spec.key} must be a number")
        if k == "integer" and x != int(x):
            raise ValueError(f"{spec.key} must be a whole number")
        lo, hi = spec.minimum, spec.maximum
        if lo is not None and hi is not None and not lo <= x <= hi:
            raise ValueError(f"{spec.key} must be between {lo:g} and {hi:g}")
        return int(x) if k == "integer" else x
    if k == "colour":
        if not isinstance(raw, str) or not _COLOUR.match(raw.strip()):
            raise ValueError(f"{spec.key} must be a colour written #rrggbb")
        return raw.strip().lower()
    if k == "choice":
        if raw not in spec.choices:
            raise ValueError(f"{spec.key} must be one of {', '.join(spec.choices)}")
        return raw
    if k == "flag":
        if isinstance(raw, bool):
            return raw
        if isinstance(raw, str) and raw.strip().lower() in ("true", "false"):
            return raw.strip().lower() == "true"
        raise ValueError(f"{spec.key} must be true or false")
    if k == "text":
        text = str(raw)
        if len(text) > _TEXT_MAX:
            raise ValueError(f"{spec.key} must be at most {_TEXT_MAX} characters")
        if not text.isascii() or not text.isprintable():
            raise ValueError(f"{spec.key} must be plain text (ASCII letters, digits, punctuation)")
        return text
    try:
        # A resolved value is a tuple of names: accept it back unchanged.
        return parse_chromosomes(",".join(raw) if isinstance(raw, tuple) else str(raw))
    except ValueError as exc:
        raise ValueError(f"{spec.key}: {exc}") from None


def resolve_options(style: Mapping[str, object], overrides: Mapping[str, object]) -> Options:
    """Defaults, then the style file, then --set; every problem is reported at once."""
    merged: dict[str, object] = {**DEFAULTS, **style, **overrides}
    problems: list[str] = []
    out: Options = {}
    for key, raw in merged.items():
        spec = OPTIONS.get(key)
        if spec is None:
            close = difflib.get_close_matches(key, list(OPTIONS), n=1)
            hint = f" Did you mean {close[0]}?" if close else ""
            problems.append(
                f"{key} is not a figure option.{hint} Run `onca figures options` to list them."
            )
            continue
        try:
            out[key] = _coerce(spec, raw)
        except ValueError as exc:
            problems.append(str(exc))
    if problems:
        raise OptionError(problems)
    return out


def _flatten(prefix: str, table: Mapping[str, object], out: dict[str, object]) -> None:
    for k, v in table.items():
        key = f"{prefix}.{k}" if prefix else k
        if isinstance(v, Mapping):
            _flatten(key, v, out)
        else:
            out[key] = v


def load_style_file(path: Path) -> dict[str, object]:
    try:
        data = tomllib.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, tomllib.TOMLDecodeError) as exc:
        raise OptionError([f"Cannot read style file {path.name}: {exc}"]) from exc
    out: dict[str, object] = {}
    _flatten("", data, out)
    return out


def parse_option_set(items: list[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in items:
        key, sep, raw = item.partition("=")
        if not sep or not key.strip():
            raise OptionError([f"--set expects key=value, got {item!r}"])
        out[key.strip()] = raw.strip()
    return out
