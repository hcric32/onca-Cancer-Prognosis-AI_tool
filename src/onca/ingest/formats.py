"""Detect and parse copy-number segment files from common callers."""

from __future__ import annotations

import gzip
import hashlib
import math
import zlib
from collections.abc import Iterable
from dataclasses import dataclass
from enum import StrEnum
from pathlib import Path
from typing import cast

import pandas as pd
from pydantic import ValidationError

from onca.errors import InputError
from onca.formatting import ploidy_problem
from onca.genome import GenomeBuild, is_nonstandard_contig, normalise_chromosome
from onca.ingest.unpack import check_unpacked_size
from onca.ingest.validate import validate_segments
from onca.models import CopyNumberSegment, TumourProfile

NEGATIVE_CLAMP_LIMIT = -0.5
MAX_LISTED_CONTIGS = 10


class SampleChoiceError(InputError):
    """The file holds several samples and none was named; ``samples`` lists them."""

    def __init__(self, samples: list[str]) -> None:
        super().__init__(
            "This file contains more than one sample; choose which one to analyse.",
            [f"Samples in file: {', '.join(samples)}."],
        )
        self.samples = samples


class SegmentFormat(StrEnum):
    ASCAT = "ascat"
    GDC_ASCAT = "gdc_ascat"
    FACETS = "facets"
    PURPLE = "purple"
    CNVKIT = "cnvkit"
    GENERIC = "generic"


@dataclass(frozen=True)
class _Spec:
    required: frozenset[str]
    chrom: str
    start: str
    end: str
    sample: str | None
    zero_based: bool


_SPECS: dict[SegmentFormat, _Spec] = {
    SegmentFormat.PURPLE: _Spec(
        frozenset(
            {
                "chromosome",
                "start",
                "end",
                "copyNumber",
                "majorAlleleCopyNumber",
                "minorAlleleCopyNumber",
            }
        ),
        "chromosome",
        "start",
        "end",
        None,
        False,
    ),
    SegmentFormat.FACETS: _Spec(
        frozenset({"chrom", "start", "end", "tcn.em", "lcn.em"}),
        "chrom",
        "start",
        "end",
        "ID",
        False,
    ),
    SegmentFormat.ASCAT: _Spec(
        frozenset({"chr", "startpos", "endpos", "nMajor", "nMinor"}),
        "chr",
        "startpos",
        "endpos",
        "sample",
        False,
    ),
    SegmentFormat.CNVKIT: _Spec(
        frozenset({"chromosome", "start", "end", "log2", "cn"}),
        "chromosome",
        "start",
        "end",
        None,
        True,
    ),
    SegmentFormat.GDC_ASCAT: _Spec(
        frozenset(
            {
                "Chromosome",
                "Start",
                "End",
                "Copy_Number",
                "Major_Copy_Number",
                "Minor_Copy_Number",
            }
        ),
        "Chromosome",
        "Start",
        "End",
        "GDC_Aliquot",
        False,
    ),
    SegmentFormat.GENERIC: _Spec(
        frozenset({"chromosome", "start", "end", "total_cn"}),
        "chromosome",
        "start",
        "end",
        "sample",
        False,
    ),
}

_LOG2_COLUMNS = frozenset({"log2", "seg.mean", "Segment_Mean"})

SUPPORTED_HELP = (
    "Supported absolute copy-number formats: ASCAT segments, GDC allele-specific copy "
    "number segment files, FACETS cncf, PURPLE somatic CNV, CNVkit `call` output "
    "(.call.cns), or a generic table with columns chromosome, start, end, total_cn "
    "(optionally major_cn, minor_cn, sample)."
)


def detect_format(columns: Iterable[str]) -> SegmentFormat:
    cols = set(columns)
    for fmt, spec in _SPECS.items():
        if spec.required <= cols:
            return fmt
    if cols & _LOG2_COLUMNS:
        raise InputError(
            "This file contains log2 copy-number ratios, but Onca needs absolute copy number.",
            [
                "Log2 ratios describe relative change, not how many copies are present, so "
                "ploidy, genome doubling and CIN signatures cannot be computed from them.",
                "If you used CNVkit, run `cnvkit.py call` (ideally with --purity and a VCF of "
                "heterozygous SNPs) and upload the resulting .call.cns file.",
                SUPPORTED_HELP,
            ],
        )
    raise InputError(
        "Onca did not recognise the columns in this file.",
        [f"Columns found: {', '.join(sorted(cols))}.", SUPPORTED_HELP],
    )


def _read_table(path: Path) -> pd.DataFrame:
    try:
        if path.name.lower().endswith(".gz"):
            check_unpacked_size(path)
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        if df.shape[1] == 1:
            df = pd.read_csv(path, sep=",", dtype=str, keep_default_na=False)
    except pd.errors.ParserError as exc:
        raise InputError("The segment file could not be read as a table.", [str(exc)]) from exc
    except (
        pd.errors.EmptyDataError,
        UnicodeDecodeError,
        EOFError,
        gzip.BadGzipFile,
        zlib.error,
    ) as exc:
        raise InputError(
            "The segment file could not be read.",
            ["It is empty, damaged or incomplete, or not a plain-text table (UTF-8)."],
        ) from exc
    if isinstance(df.index, pd.MultiIndex):
        raise InputError("This file has rows with more columns than its header.")
    if not isinstance(df.index, pd.RangeIndex) and len(df) and (df.iloc[:, -1] == "").all():
        raise InputError("Each row in this file ends with an extra separator; remove it.")
    # One column more than the header is R's row names (write.table), which pandas takes as the
    # index. Number the rows by position instead.
    return df.reset_index(drop=True)


def _num(value: str) -> float | None:
    v = value.strip()
    if v == "" or v.upper() in {"NA", "NAN", "NULL"}:
        return None
    number = float(v)
    if not math.isfinite(number):
        raise ValueError(f"{v!r} is not a finite number")
    return number


def _position(value: str) -> int:
    number = _num(value)
    if number is None:
        raise ValueError("missing start or end position")
    return int(number)


def _clamp(value: float | None) -> float | None:
    if value is not None and NEGATIVE_CLAMP_LIMIT <= value < 0:
        return 0.0
    return value


_PYDANTIC_VALUE_ERROR_PREFIX = "Value error, "


def _plain_message(exc: ValidationError) -> str:
    """Reduce pydantic's developer-facing ValidationError text to one plain sentence."""
    messages = []
    for error in exc.errors():
        msg = error["msg"]
        if msg.startswith(_PYDANTIC_VALUE_ERROR_PREFIX):
            msg = msg[len(_PYDANTIC_VALUE_ERROR_PREFIX) :]
        messages.append(msg)
    return "; ".join(messages)


def _alleles(
    fmt: SegmentFormat, row: pd.Series[str]
) -> tuple[float | None, float | None, float | None]:
    """Return (total, major, minor) for one row."""
    if fmt is SegmentFormat.ASCAT:
        ma, mi = _num(row["nMajor"]), _num(row["nMinor"])
        total = None if ma is None or mi is None else ma + mi
        return total, ma, mi
    if fmt is SegmentFormat.FACETS:
        total, lcn = _num(row["tcn.em"]), _num(row["lcn.em"])
        if total is None or lcn is None:
            return total, None, None
        return total, total - lcn, lcn
    if fmt is SegmentFormat.PURPLE:
        return (
            _clamp(_num(row["copyNumber"])),
            _clamp(_num(row["majorAlleleCopyNumber"])),
            _clamp(_num(row["minorAlleleCopyNumber"])),
        )
    if fmt is SegmentFormat.CNVKIT:
        total = _num(row["cn"])
        a = _num(row["cn1"]) if "cn1" in row.index else None
        b = _num(row["cn2"]) if "cn2" in row.index else None
        if a is None or b is None:
            return total, None, None
        return total, max(a, b), min(a, b)
    if fmt is SegmentFormat.GDC_ASCAT:
        total = _num(row["Copy_Number"])
        ma, mi = _num(row["Major_Copy_Number"]), _num(row["Minor_Copy_Number"])
        if total is not None and ma is not None and mi is not None and total != ma + mi:
            raise ValueError(
                f"Copy_Number {total:g} is not Major_Copy_Number + Minor_Copy_Number "
                f"({ma:g} + {mi:g})"
            )
        return total, ma, mi
    total = _num(row["total_cn"])
    ma = _num(row["major_cn"]) if "major_cn" in row.index else None
    mi = _num(row["minor_cn"]) if "minor_cn" in row.index else None
    return total, ma, mi


def _select_sample(
    df: pd.DataFrame, column: str | None, sample: str | None
) -> tuple[pd.DataFrame, str | None]:
    if column is None or column not in df.columns:
        if sample is not None:
            raise InputError(f"Sample {sample!r} not found: this file has no sample column.")
        return df, None
    names = sorted(df[column].unique().tolist())
    if not names:
        raise InputError("The file contains no copy-number segments.")
    if sample is None:
        if len(names) > 1:
            raise SampleChoiceError(names)
        return df, names[0]
    if sample not in names:
        raise InputError(
            f"Sample {sample!r} not found in this file.", [f"Samples in file: {', '.join(names)}."]
        )
    return df[df[column] == sample], sample


def _dropped_contigs_note(dropped: list[str]) -> str:
    names = list(dict.fromkeys(dropped))
    listed = ", ".join(names[:MAX_LISTED_CONTIGS])
    if len(names) > MAX_LISTED_CONTIGS:
        listed += f" and {len(names) - MAX_LISTED_CONTIGS} more"
    noun = "segment" if len(dropped) == 1 else "segments"
    return (
        f"Ignored {len(dropped)} {noun} on non-standard contigs ({listed}); Onca analyses "
        "chromosomes 1-22, X and Y only."
    )


FACETS_CELL_FRACTION = "cf.em"
FACETS_CELL_FRACTION_NOTE = (
    "This FACETS file gives the fraction of cells for each segment (cf.em). Onca does not use "
    "it: every segment is read as if all tumour cells had it, so a change in only some tumour "
    "cells counts in full."
)


def _has_partial_cell_fraction(df: pd.DataFrame) -> bool:
    if FACETS_CELL_FRACTION not in df.columns:
        return False
    values = pd.to_numeric(df[FACETS_CELL_FRACTION], errors="coerce")
    return bool((values < 1).any())


def _swapped_alleles_note(n: int) -> str:
    noun = "segment" if n == 1 else "segments"
    return (
        f"{n} {noun} listed a minor copy number above the major one; Onca took the larger as "
        "the major. Check that the file's columns are what their names say."
    )


def load_profile(
    path: Path,
    build: GenomeBuild,
    sample: str | None = None,
    purity: float | None = None,
    ploidy: float | None = None,
    *,
    unnamed: str | None = None,
) -> TumourProfile:
    """Read a segments file. ``unnamed`` labels the sample when the file does not name it
    (default: the file name up to its first dot)."""
    if (problem := ploidy_problem(ploidy)) is not None:
        raise InputError(problem)
    raw = path.read_bytes()
    df = _read_table(path)
    fmt = detect_format(df.columns)
    spec = _SPECS[fmt]
    df, chosen = _select_sample(df, spec.sample, sample)

    segments: list[CopyNumberSegment] = []
    problems: list[str] = []
    dropped: list[str] = []
    n_swapped = 0
    positions = cast("list[int]", df.index.tolist())  # original row positions survive filtering
    for pos, (_, row) in zip(positions, df.iterrows(), strict=True):
        typed_row = cast("pd.Series[str]", row)
        line = pos + 2  # header is row 1
        if is_nonstandard_contig(typed_row[spec.chrom]):
            dropped.append(str(typed_row[spec.chrom]).strip())
            continue
        try:
            total, ma, mi = _alleles(fmt, typed_row)
            if total is None:
                raise ValueError("missing total copy number")
            if ma is not None and mi is not None and mi > ma:
                ma, mi = mi, ma
                n_swapped += 1
            start = _position(typed_row[spec.start]) + (1 if spec.zero_based else 0)
            segments.append(
                CopyNumberSegment(
                    chromosome=normalise_chromosome(typed_row[spec.chrom]),
                    start=start,
                    end=_position(typed_row[spec.end]),
                    total_cn=total,
                    major_cn=ma,
                    minor_cn=mi,
                )
            )
        except ValidationError as exc:
            problems.append(f"row {line}: {_plain_message(exc)}")
        except ValueError as exc:
            problems.append(f"row {line}: {exc}")
    if problems:
        raise InputError("Some rows could not be read.", problems)

    notes: list[str] = []
    if dropped:
        notes.append(_dropped_contigs_note(dropped))
    if n_swapped:
        notes.append(_swapped_alleles_note(n_swapped))
    if fmt is SegmentFormat.FACETS and _has_partial_cell_fraction(df):
        notes.append(FACETS_CELL_FRACTION_NOTE)
    return TumourProfile(
        sample_label=chosen or unnamed or path.name.split(".")[0],
        build=build,
        source_format=fmt.value,
        segments=validate_segments(segments, build),
        input_sha256=hashlib.sha256(raw).hexdigest(),
        purity=purity,
        ploidy=ploidy,
        ingest_notes=tuple(notes),
    )
