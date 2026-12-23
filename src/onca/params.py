"""User-settable analysis parameters with standard defaults (evidence-layer spec §5a).

Every cutoff a tool uses is a named parameter. Defaults reproduce Onca's validated behaviour;
any override is recorded in provenance and labels the affected findings as custom.
"""

from __future__ import annotations

import math
import tomllib
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

from onca.tools.base import Param


class ParamError(Exception):
    """One or more user parameters are unknown, malformed or out of range."""

    def __init__(self, problems: list[str]) -> None:
        super().__init__("Invalid analysis parameters: " + "; ".join(problems) + ".")
        self.problems = problems


@dataclass(frozen=True)
class ParamSpec:
    key: str
    tool: str
    default: float
    minimum: float
    maximum: float
    units: str
    meaning: str
    source: str


def _spec(
    key: str, tool: str, default: float, lo: float, hi: float, units: str, meaning: str, source: str
) -> ParamSpec:
    return ParamSpec(key, tool, default, lo, hi, units, meaning, source)


_TAYLOR = "Taylor et al., Cancer Cell 2018"
_BIELSKI = "Bielski et al., Nature Genetics 2018"
_GISTIC = "GISTIC-style five-level states (Onca gene panel v1.1)"
_ONCA = "Onca evidence-layer spec 2026-10-07 (owner decision)"
_ONCA_CONVENTION = (
    "Onca convention, not from the literature (evidence-layer spec §10, 2026-10-09; "
    "owner to confirm)"
)

PARAMS: dict[str, ParamSpec] = {
    s.key: s
    for s in (
        _spec(
            "arm.gain_offset",
            "aneuploidy",
            0.5,
            0.1,
            1.5,
            "copies",
            "a segment counts as gained at baseline + this many copies or more",
            _TAYLOR,
        ),
        _spec(
            "arm.loss_offset",
            "aneuploidy",
            0.5,
            0.1,
            1.5,
            "copies",
            "a segment counts as lost at baseline - this many copies or fewer",
            _TAYLOR,
        ),
        _spec(
            "arm.altered_fraction",
            "aneuploidy",
            0.8,
            0.5,
            1.0,
            "fraction of arm length",
            "an arm is gained or lost when at least this share of it is altered one way",
            _TAYLOR,
        ),
        _spec(
            "arm.neutral_fraction",
            "aneuploidy",
            0.2,
            0.0,
            0.5,
            "fraction of arm length",
            "an arm is neutral when less than this share is gained and less is lost",
            _TAYLOR,
        ),
        _spec(
            "arm.min_coverage",
            "aneuploidy",
            0.5,
            0.1,
            1.0,
            "fraction of arm length",
            "an arm is called only when segments cover at least this share of it",
            _TAYLOR,
        ),
        _spec(
            "arm.borderline",
            "aneuploidy",
            0.05,
            0.0,
            0.2,
            "fraction of arm length",
            "an arm call within this distance of its cutoff is flagged borderline",
            _ONCA,
        ),
        _spec(
            "gene.gain_offset",
            "gene_cn",
            0.5,
            0.1,
            1.5,
            "copies",
            "a gene is gained at baseline + this many copies or more",
            _GISTIC,
        ),
        _spec(
            "gene.loss_offset",
            "gene_cn",
            0.5,
            0.1,
            1.5,
            "copies",
            "a gene is lost at baseline - this many copies or fewer",
            _GISTIC,
        ),
        _spec(
            "gene.deep_deletion_cn",
            "gene_cn",
            0.5,
            0.1,
            1.0,
            "copies",
            "deep deletion when any overlapping segment is below this copy number",
            _GISTIC,
        ),
        _spec(
            "gene.amp_ploidy_factor",
            "gene_cn",
            2.0,
            1.25,
            5.0,
            "x ploidy",
            "amplification when the gene's minimum copy number is at least this times ploidy",
            _GISTIC,
        ),
        _spec(
            "gene.borderline",
            "gene_cn",
            0.1,
            0.0,
            0.5,
            "copies",
            "a gene call within this many copies of its cutoff is flagged borderline",
            _ONCA,
        ),
        _spec(
            "region.max_gap",
            "gene_cn",
            100_000,
            0,
            5_000_000,
            "bp",
            "neighbouring amplified (or deep-deleted) segments are merged into one region across "
            "an unmeasured gap of at most this many base pairs, never across the centromere",
            _ONCA_CONVENTION,
        ),
        _spec(
            "wgd.fraction",
            "wgd",
            0.5,
            0.3,
            0.7,
            "fraction of autosomal genome",
            "WGD when more than this share of the genome has a doubled major allele",
            _BIELSKI,
        ),
        _spec(
            "wgd.counted_major_cn",
            "wgd",
            1.5,
            1.0,
            3.0,
            "copies",
            "a segment's major allele counts as doubled at this copy number or more "
            "(1.5 = two or more after rounding)",
            _BIELSKI,
        ),
        _spec(
            "wgd.borderline",
            "wgd",
            0.05,
            0.0,
            0.2,
            "fraction of autosomal genome",
            "a WGD call within this distance of its cutoff is flagged borderline",
            _ONCA,
        ),
    )
}

# (lower key, upper key): the lower must be strictly below the upper.
_ORDERED = (("arm.neutral_fraction", "arm.altered_fraction"),)


def tool_params(tool: str) -> list[ParamSpec]:
    return [s for s in PARAMS.values() if s.tool == tool]


def value(params: Mapping[str, Param], key: str) -> float:
    """The override for `key` if present, else its default."""
    raw = params.get(key, PARAMS[key].default)
    return float(raw)


def effective(tool: str, overrides: Mapping[str, Param]) -> dict[str, float]:
    return {s.key: value(overrides, s.key) for s in tool_params(tool)}


def number_text(x: float) -> str:
    """A number for an error message: whole numbers in full with separators (5,000,000)."""
    return f"{int(x):,}" if x == int(x) else f"{x:g}"


def _finite(val: object) -> float | None:
    """`val` as a finite float, or None when it is not a number, is infinite or NaN, or is too
    large to hold as a float (a huge TOML integer)."""
    if isinstance(val, bool) or not isinstance(val, int | float):
        return None
    try:
        number = float(val)
    except OverflowError:
        return None
    return number if math.isfinite(number) else None


def resolve_user_params(raw: Mapping[str, object]) -> dict[str, dict[str, Param]]:
    problems: list[str] = []
    clean: dict[str, float] = {}
    for key, val in raw.items():
        spec = PARAMS.get(key)
        if spec is None:
            problems.append(f"unknown parameter {key} (see `onca params show`)")
            continue
        number = _finite(val)
        if number is None:
            problems.append(f"{key} must be a number")
            continue
        if not spec.minimum <= number <= spec.maximum:
            problems.append(
                f"{key} must be between {number_text(spec.minimum)} and "
                f"{number_text(spec.maximum)} {spec.units} (got {number_text(number)})"
            )
            continue
        clean[key] = number
    for lower, upper in _ORDERED:
        lo = clean.get(lower, PARAMS[lower].default)
        hi = clean.get(upper, PARAMS[upper].default)
        if (lower in clean or upper in clean) and not lo < hi:
            problems.append(
                f"{lower} ({number_text(lo)}) must be below {upper} ({number_text(hi)})"
            )
    if problems:
        raise ParamError(problems)
    out: dict[str, dict[str, Param]] = {}
    for key, val in clean.items():
        out.setdefault(PARAMS[key].tool, {})[key] = val
    return out


def load_params_file(path: Path) -> dict[str, object]:
    try:
        data = tomllib.loads(path.read_text(encoding="utf-8"))
    except tomllib.TOMLDecodeError as exc:
        raise ParamError([f"{path.name} is not valid TOML ({exc})"]) from exc
    except UnicodeDecodeError as exc:
        raise ParamError([f"{path.name} is not plain text (UTF-8)"]) from exc
    except OSError as exc:
        raise ParamError([f"cannot read {path} ({exc.strerror or exc})"]) from exc
    flat: dict[str, object] = {}

    def walk(prefix: str, node: Mapping[str, object]) -> None:
        for k, v in node.items():
            key = f"{prefix}.{k}" if prefix else k
            if isinstance(v, dict):
                walk(key, v)
            else:
                flat[key] = v

    walk("", data)
    return flat


def parse_set(items: list[str]) -> dict[str, object]:
    out: dict[str, object] = {}
    for item in items:
        key, sep, raw = item.partition("=")
        if not sep or not key.strip():
            raise ParamError([f"--set expects key=value, got {item!r}"])
        try:
            out[key.strip()] = float(raw)
        except ValueError:
            out[key.strip()] = raw.strip()
    return out


_ONCA_COMPARE = (
    "Onca convention, not from the literature (comparison spec 2026-10-14; owner confirmed)"
)

# Comparison parameters. Kept apart from PARAMS: they are not analysis parameters, so
# `onca analyse` does not accept them and they can never mark a result as custom.
COMPARE_PARAMS: dict[str, ParamSpec] = {
    s.key: s
    for s in (
        _spec(
            "compare.region_overlap",
            "compare",
            0.5,
            0.1,
            1.0,
            "fraction of region length",
            "two tumours' regions of the same type match when the overlap covers at least "
            "this share of each tumour's region",
            _ONCA_COMPARE,
        ),
    )
}


def resolve_compare_params(raw: Mapping[str, object]) -> dict[str, float]:
    """Every comparison parameter with the user's value or its default."""
    problems: list[str] = []
    out = {k: s.default for k, s in COMPARE_PARAMS.items()}
    for key, val in raw.items():
        spec = COMPARE_PARAMS.get(key)
        if spec is None:
            problems.append(f"unknown comparison parameter {key} (see `onca params show`)")
            continue
        number = _finite(val)
        if number is None:
            problems.append(f"{key} must be a number")
        elif not spec.minimum <= number <= spec.maximum:
            problems.append(
                f"{key} must be between {number_text(spec.minimum)} and "
                f"{number_text(spec.maximum)} {spec.units} (got {number_text(number)})"
            )
        else:
            out[key] = number
    if problems:
        raise ParamError(problems)
    return out
