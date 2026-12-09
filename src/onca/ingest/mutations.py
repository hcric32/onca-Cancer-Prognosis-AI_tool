"""Read somatic single-nucleotide variants (with read counts) from a MAF or VCF file."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
from collections import Counter
from pathlib import Path
from typing import IO, Literal

from pydantic import BaseModel, ConfigDict

from onca.errors import InputError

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
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    return io.StringIO(raw.decode("utf-8-sig"), newline="")


def _strip_chr(name: str) -> str:
    name = name.strip()
    return name[3:] if name.lower().startswith("chr") else name


def _count(value: str) -> int | None:
    v = value.strip()
    if v in {"", ".", "NA", "NaN"}:
        return None
    try:
        return int(float(v))
    except ValueError:
        return None


def _detect_format(path: Path, first_line: str) -> Literal["maf", "vcf"]:
    name = path.name.lower().removesuffix(".gz")
    if name.endswith(".vcf") or first_line.startswith("##fileformat=VCF"):
        return "vcf"
    if name.endswith(".maf") or "t_alt_count" in first_line:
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


def _read_maf(text: IO[str], sample: str | None) -> tuple[_Collector, str | None]:
    reader = csv.DictReader(text, delimiter="\t")
    rows = [r for r in reader if r and not (r.get("Hugo_Symbol") or "").startswith("#")]
    fields = set(reader.fieldnames or [])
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
    col = _Collector()
    for r in rows:
        col.add(
            r["Chromosome"],
            r["Start_Position"],
            r["Reference_Allele"],
            r["Tumor_Seq_Allele2"],
            _count(r["t_ref_count"]),
            _count(r["t_alt_count"]),
        )
    return col, chosen


def _read_vcf(text: IO[str], sample: str | None) -> tuple[_Collector, str | None]:
    samples: list[str] | None = None
    has_ad_header = False
    records: list[list[str]] = []
    for line in text:
        line = line.rstrip("\r\n")
        if line.startswith("##"):
            if line.startswith("##FORMAT=<ID=AD,"):
                has_ad_header = True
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
        if len(r) <= idx:
            continue
        if r[6] not in {"PASS", "."}:
            col.dropped["filter"] += 1
            continue
        fmt = r[8].split(":")
        ad: list[int | None] = []
        if "AD" in fmt:
            parts = r[idx].split(":")
            pos_ad = fmt.index("AD")
            if pos_ad < len(parts):
                ad = [_count(x) for x in parts[pos_ad].split(",")]
        for i, alt in enumerate(r[4].split(",")):
            ref_n = ad[0] if len(ad) > 0 else None
            alt_n = ad[i + 1] if len(ad) > i + 1 else None
            col.add(r[0], r[1], r[3], alt, ref_n, alt_n)
    return col, chosen


def read_mutations(path: Path, sample: str | None = None) -> MutationSet:
    """Read autosomal single-base SNVs with read counts from a MAF or VCF (optionally gzipped)."""
    raw = path.read_bytes()
    with _open_text(path) as text:
        first_line = text.readline()
        text.seek(0)
        fmt = _detect_format(path, first_line)
        col, chosen = _read_vcf(text, sample) if fmt == "vcf" else _read_maf(text, sample)
    return MutationSet(
        snvs=tuple(col.snvs),
        source_format=fmt,
        sample=chosen,
        input_sha256=hashlib.sha256(raw).hexdigest(),
        notes=col.notes(),
    )
