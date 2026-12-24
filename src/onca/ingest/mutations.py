"""Read somatic single-nucleotide variants (with read counts) from a MAF or VCF file."""

from __future__ import annotations

import gzip
import hashlib
import io
import re
import zlib
from collections import Counter
from pathlib import Path
from typing import IO, Literal

from pydantic import BaseModel, ConfigDict

from onca.errors import InputError
from onca.genome import GenomeBuild, chromosome_length
from onca.ingest.unpack import check_unpacked_size

_AUTOSOMES = frozenset(str(i) for i in range(1, 23))
_BASES = frozenset("ACGT")

_NO_AD_HELP = (
    "This VCF has no AD (allelic depth) field, so Onca cannot tell how many reads support "
    "each mutation. Use a caller that writes AD (for example Mutect2), or supply a MAF file "
    "with the t_ref_count and t_alt_count columns."
)

# Order matters: this is the order the dropped-row notes are written in.
_DROP_TEXT = {
    "filter": "FILTER was not PASS",
    "not_snv": "not a single-base substitution (indel or multi-base change)",
    "non_autosomal": "not on chromosomes 1-22 (X, Y, mitochondrial or other contigs)",
    "no_counts": "no usable read counts",
    "no_alt": "no supporting reads (alt count 0)",
    "duplicate": "duplicate of an earlier row (same chromosome, position, ref and alt)",
}


# Spellings of the build seen in MAF NCBI_Build columns and VCF ##reference lines.
_BUILD_WORDS: dict[str, GenomeBuild] = {
    "37": GenomeBuild.GRCH37,
    "grch37": GenomeBuild.GRCH37,
    "hg19": GenomeBuild.GRCH37,
    "b37": GenomeBuild.GRCH37,
    "hs37d5": GenomeBuild.GRCH37,
    "human_g1k_v37": GenomeBuild.GRCH37,
    "38": GenomeBuild.GRCH38,
    "grch38": GenomeBuild.GRCH38,
    "hg38": GenomeBuild.GRCH38,
    "hs38": GenomeBuild.GRCH38,
    "hs38dh": GenomeBuild.GRCH38,
    "assembly38": GenomeBuild.GRCH38,
}
# Matched as whole tokens inside a VCF ##reference value (a path or a name).
_REFERENCE_TOKEN = re.compile(
    r"(?<![a-z0-9])(grch37|hg19|b37|hs37d5|human_g1k_v37|grch38|hg38|hs38dh|hs38|assembly38)"
    r"(?![a-z0-9])"
)
_CONTIG = re.compile(r"##contig=<ID=([^,>]+),.*?length=(\d+)")


class SNV(BaseModel):
    model_config = ConfigDict(frozen=True)

    chromosome: str
    position: int
    ref: str
    alt: str
    ref_count: int
    alt_count: int


class MutationSet(BaseModel):
    model_config = ConfigDict(frozen=True)

    snvs: tuple[SNV, ...]
    source_format: Literal["maf", "vcf"]
    sample: str | None
    input_sha256: str
    notes: tuple[str, ...]


def _open_text(path: Path) -> IO[str]:
    raw = path.read_bytes()
    try:
        if raw[:2] == b"\x1f\x8b":
            check_unpacked_size(path)
            raw = gzip.decompress(raw)
        text = raw.decode("utf-8-sig")
    except (EOFError, gzip.BadGzipFile, zlib.error, UnicodeDecodeError) as exc:
        raise InputError(
            "The mutation file could not be read.",
            ["It is damaged or incomplete, or not plain text (UTF-8)."],
        ) from exc
    return io.StringIO(text, newline="")


def _strip_chr(name: str) -> str:
    name = name.strip()
    return name[3:] if name.lower().startswith("chr") else name


def _count(value: str) -> int | None:
    v = value.strip()
    if v in {"", ".", "NA", "NaN"}:
        return None
    try:
        return int(float(v))
    except (ValueError, OverflowError):  # OverflowError: "inf"
        return None


def _to_maf_header(text: IO[str]) -> tuple[str, int]:
    """Move past the comment lines a MAF may start with (such as "#version 2.4", which vcf2maf
    writes). Returns the header line and its row number, leaving ``text`` at its start."""
    number = 1
    while True:
        at = text.tell()
        line = text.readline()
        if line and (line.startswith("#") or not line.strip()):
            number += 1
            continue
        text.seek(at)
        return line, number


def _detect_format(path: Path, first_line: str, header_line: str) -> Literal["maf", "vcf"]:
    name = path.name.lower().removesuffix(".gz")
    if name.endswith(".vcf") or first_line.startswith("##fileformat=VCF"):
        return "vcf"
    if name.endswith(".maf") or "t_alt_count" in header_line:
        return "maf"
    raise InputError(
        "Onca did not recognise this mutation file.",
        ["Supported mutation files: a MAF (with t_ref_count and t_alt_count) or a VCF with AD."],
    )


def _is_snv(ref: str, alt: str) -> bool:
    return len(ref) == 1 and len(alt) == 1 and ref.upper() in _BASES and alt.upper() in _BASES


class _Collector:
    def __init__(self) -> None:
        self.snvs: list[SNV] = []
        self.dropped: Counter[str] = Counter()
        self._seen: set[tuple[str, int, str, str]] = set()

    def add(
        self, chrom: str, pos: str, ref: str, alt: str, ref_n: int | None, alt_n: int | None
    ) -> None:
        chrom = _strip_chr(chrom)
        try:
            position = int(pos)
        except ValueError:
            raise InputError(
                "A mutation has a position that is not a whole number.",
                [f"Chromosome {chrom}, position {pos!r}."],
            ) from None
        ref, alt = ref.strip().upper(), alt.strip().upper()
        if not _is_snv(ref, alt):
            self.dropped["not_snv"] += 1
            return
        if chrom not in _AUTOSOMES:
            self.dropped["non_autosomal"] += 1
            return
        if ref_n is None or alt_n is None:
            self.dropped["no_counts"] += 1
            return
        if alt_n < 1:
            self.dropped["no_alt"] += 1
            return
        key = (chrom, position, ref, alt)
        if key in self._seen:
            self.dropped["duplicate"] += 1
            return
        self._seen.add(key)
        self.snvs.append(
            SNV(
                chromosome=chrom,
                position=position,
                ref=ref,
                alt=alt,
                ref_count=ref_n,
                alt_count=alt_n,
            )
        )

    def notes(self) -> tuple[str, ...]:
        out = []
        for key, text in _DROP_TEXT.items():
            n = self.dropped[key]
            if n:
                noun = "mutation" if n == 1 else "mutations"
                out.append(f"Dropped {n} {noun}: {text}.")
        return tuple(out)


def _maf_builds(rows: list[dict[str, str]]) -> set[str]:
    return {(r.get("NCBI_Build") or "").strip() for r in rows} - {"", "NA", "."}


# The MAF columns Onca reads; a row must hold every one of them that the header names.
_MAF_COLUMNS = frozenset(
    {
        "Chromosome",
        "Start_Position",
        "Reference_Allele",
        "Tumor_Seq_Allele2",
        "t_ref_count",
        "t_alt_count",
        "Tumor_Sample_Barcode",
        "NCBI_Build",
        "FILTER",
    }
)
# As for a VCF, plus the ways a MAF writes "no value".
_MAF_FILTER_KEPT = frozenset({"PASS", ".", "", "NA"})


def _maf_fields(line: str) -> list[str]:
    """Split on tabs only: a stray quote must not join rows. A field quoted as a whole (as R
    writes text) loses its quotes."""
    return [
        f[1:-1].replace('""', '"') if len(f) >= 2 and f[0] == f[-1] == '"' else f
        for f in line.rstrip("\r\n").split("\t")
    ]


def _maf_rows(text: IO[str], first_row: int) -> tuple[list[str], list[dict[str, str]]]:
    """The header's names and one dict per data row; ``first_row`` is the header's row number."""
    names = _maf_fields(text.readline())
    n_read = max((i + 1 for i, name in enumerate(names) if name in _MAF_COLUMNS), default=0)
    rows: list[dict[str, str]] = []
    for number, line in enumerate(text, first_row + 1):
        if not line.strip() or line.startswith("#"):
            continue
        values = _maf_fields(line)
        if len(values) < n_read or any(v.strip() for v in values[len(names) :]):
            raise InputError(
                "A row in this MAF does not match its header.",
                [f"row {number}: {len(values)} columns; the header has {len(names)}."],
            )
        rows.append(dict(zip(names, values, strict=False)))
    return names, rows


def _read_maf(
    text: IO[str], sample: str | None, header_row: int
) -> tuple[_Collector, str | None, set[GenomeBuild | str]]:
    names_in_header, rows = _maf_rows(text, header_row)
    fields = set(names_in_header)
    needed = {"Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2"}
    missing = sorted(needed - fields)
    if missing or not {"t_ref_count", "t_alt_count"} <= fields:
        raise InputError(
            "This MAF is missing columns Onca needs.",
            [
                f"Missing: {', '.join(missing) if missing else 't_ref_count, t_alt_count'}.",
                "Onca needs Chromosome, Start_Position, Reference_Allele, Tumor_Seq_Allele2, "
                "t_ref_count and t_alt_count.",
            ],
        )
    chosen = sample
    if "Tumor_Sample_Barcode" in fields:
        names = sorted({r["Tumor_Sample_Barcode"] for r in rows})
        if sample is None and len(names) > 1:
            raise InputError(
                "This file contains more than one sample; choose which one to analyse.",
                [f"Samples in file: {', '.join(names)}."],
            )
        if sample is not None and sample not in names:
            raise InputError(
                f"Sample {sample!r} not found in this file.",
                [f"Samples in file: {', '.join(names)}."],
            )
        chosen = sample or (names[0] if names else None)
        rows = [r for r in rows if r["Tumor_Sample_Barcode"] == chosen]
    elif sample is not None:
        raise InputError(f"Sample {sample!r} not found: this file has no sample column.")
    stated: set[GenomeBuild | str] = {_BUILD_WORDS.get(b.lower(), b) for b in _maf_builds(rows)}
    col = _Collector()
    for r in rows:
        if "FILTER" in fields and r["FILTER"].strip() not in _MAF_FILTER_KEPT:
            col.dropped["filter"] += 1
            continue
        col.add(
            r["Chromosome"],
            r["Start_Position"],
            r["Reference_Allele"],
            r["Tumor_Seq_Allele2"],
            _count(r["t_ref_count"]),
            _count(r["t_alt_count"]),
        )
    return col, chosen, stated


def _contig_build(chrom: str, length: int) -> GenomeBuild | None:
    for build in GenomeBuild:
        try:
            if chromosome_length(build, chrom) == length:
                return build
        except KeyError:
            return None
    return None


def _read_vcf(
    text: IO[str], sample: str | None
) -> tuple[_Collector, str | None, set[GenomeBuild | str]]:
    samples: list[str] | None = None
    has_ad_header = False
    records: list[list[str]] = []
    from_contigs: set[GenomeBuild] = set()
    from_reference: set[GenomeBuild] = set()
    for line in text:
        line = line.rstrip("\r\n")
        if line.startswith("##"):
            if line.startswith("##FORMAT=<ID=AD,"):
                has_ad_header = True
            elif (m := _CONTIG.match(line)) is not None:
                if (b := _contig_build(_strip_chr(m.group(1)), int(m.group(2)))) is not None:
                    from_contigs.add(b)
            elif line.startswith("##reference="):
                for word in _REFERENCE_TOKEN.findall(line.lower()):
                    from_reference.add(_BUILD_WORDS[word])
        elif line.startswith("#CHROM"):
            samples = line.split("\t")[9:]
        elif line.strip():
            fields = line.split("\t")
            if len(fields) < 9:
                raise InputError(
                    "A row in this VCF has too few columns.",
                    [
                        f"Row starting {line[:40]!r} has {len(fields)} columns; a VCF row "
                        "needs at least 9 (through FORMAT) plus a sample column."
                    ],
                )
            records.append(fields)
    if samples is None:
        raise InputError("This VCF has no #CHROM header line.")
    if not has_ad_header and not any("AD" in r[8].split(":") for r in records if len(r) > 8):
        raise InputError(_NO_AD_HELP)
    if not samples:
        raise InputError("This VCF has no sample columns, so there are no read counts to use.")
    if sample is None:
        if len(samples) > 1:
            raise InputError(
                "This VCF contains more than one sample; choose which one to analyse "
                "(normally the tumour).",
                [f"Samples in file: {', '.join(samples)}."],
            )
        chosen = samples[0]
    elif sample not in samples:
        raise InputError(
            f"Sample {sample!r} not found in this file.",
            [f"Samples in file: {', '.join(samples)}."],
        )
    else:
        chosen = sample
    idx = 9 + samples.index(chosen)

    col = _Collector()
    for r in records:
        if r[6] not in {"PASS", "."}:
            col.dropped["filter"] += 1
            continue
        fmt = r[8].split(":")
        ad: list[int | None] = []
        if "AD" in fmt and len(r) > idx:  # a row that stops short has no counts: it is counted
            parts = r[idx].split(":")
            pos_ad = fmt.index("AD")
            if pos_ad < len(parts):
                ad = [_count(x) for x in parts[pos_ad].split(",")]
        for i, alt in enumerate(r[4].split(",")):
            ref_n = ad[0] if len(ad) > 0 else None
            alt_n = ad[i + 1] if len(ad) > i + 1 else None
            col.add(r[0], r[1], r[3], alt, ref_n, alt_n)
    # Contig lengths are exact; the ##reference line is only a file name.
    stated: set[GenomeBuild | str] = set(from_contigs or from_reference)
    return col, chosen, stated


def _check_build(stated: set[GenomeBuild | str], build: GenomeBuild) -> str | None:
    """Refuse a mutation file on another build; return a note when it states none."""
    if not stated:
        return (
            f"The mutation file does not state its genome build; Onca assumed {build.value}, "
            "the build given for the segments."
        )
    if len(stated) > 1:
        raise InputError(
            "This mutation file states more than one genome build.",
            [f"Builds found: {', '.join(sorted(str(s) for s in stated))}."],
        )
    (only,) = stated
    if not isinstance(only, GenomeBuild):
        raise InputError(
            f"Onca did not recognise the genome build {only!r} in this mutation file.",
            ["Supported builds: GRCh37 (hg19) and GRCh38 (hg38)."],
        )
    if only is not build:
        raise InputError(
            f"The mutation file is on {only.value} but the segments were given as {build.value}.",
            [
                "Mutation positions and segment positions must use the same genome build, "
                "or mutations land in the wrong copy-number segments.",
                "Use a mutation file on the same build as the segments, or lift one over to match.",
            ],
        )
    return None


def read_mutations(path: Path, sample: str | None = None, *, build: GenomeBuild) -> MutationSet:
    """Read autosomal single-base SNVs with read counts from a MAF or VCF (optionally gzipped).

    ``build`` is the segments' genome build: a file stating another build is refused.
    """
    raw = path.read_bytes()
    with _open_text(path) as text:
        first_line = text.readline()
        text.seek(0)
        header_line, header_row = _to_maf_header(text)
        fmt = _detect_format(path, first_line, header_line)
        if fmt == "vcf":
            text.seek(0)
            col, chosen, stated = _read_vcf(text, sample)
        else:
            col, chosen, stated = _read_maf(text, sample, header_row)
    build_note = _check_build(stated, build)
    return MutationSet(
        snvs=tuple(col.snvs),
        source_format=fmt,
        sample=chosen,
        input_sha256=hashlib.sha256(raw).hexdigest(),
        notes=(*col.notes(), *([build_note] if build_note else [])),
    )
