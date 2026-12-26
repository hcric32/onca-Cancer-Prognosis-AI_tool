"""Read gene, effect and label columns from a MAF, for the panel's tumour suppressors.

Used by the two-hit check, after ``read_mutations`` has accepted the same file.
"""

from __future__ import annotations

import re
from functools import cache
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict

from onca.annotation import PanelGene, _data_text, gene_panel
from onca.genome import GenomeBuild
from onca.ingest.mutations import (
    _MAF_FILTER_KEPT,
    _check_build,
    _count,
    _detect_format,
    _maf_rows,
    _open_text,
    _read_maf,
    _strip_chr,
    _to_maf_header,
)

Label = Literal["breaking", "clinvar", "hotspot", "clinvar_and_hotspot", "uncertain"]
Reason = Literal["vcf", "no_annotation", "no_passing_rows"]

FLANK = 5_000  # bases either side of a gene that still count as the gene
BREAKING = frozenset(
    {
        "Nonsense_Mutation",
        "Frame_Shift_Del",
        "Frame_Shift_Ins",
        "Splice_Site",
        "Translation_Start_Site",
    }
)
NEEDS_LABEL = frozenset({"Missense_Mutation", "In_Frame_Del", "In_Frame_Ins", "Nonstop_Mutation"})
# Standard MAF effects that are ignored. Any effect not named here or above is one Onca does not
# judge: "Unknown", start- and stop-codon changes, or another vocabulary ("stop_gained").
_IGNORED = frozenset(
    {
        "Silent",
        "Intron",
        "3'UTR",
        "5'UTR",
        "3'Flank",
        "5'Flank",
        "IGR",
        "RNA",
        "lincRNA",
        "Splice_Region",
    }
)
_RECOGNISED = BREAKING | NEEDS_LABEL | _IGNORED
_BENIGN = frozenset({"benign", "likely_benign"})
_PATHOGENIC = frozenset({"pathogenic", "likely_pathogenic"})
_NO_VALUE = frozenset({"", ".", "NA"})
_NO_SYMBOL = frozenset({"", ".", "-", "na", "n/a", "nan", "none", "unknown"})  # in lower case
# Rows that agree in all of these are the same row given twice.
_COLUMNS = (
    "Hugo_Symbol",
    "Chromosome",
    "Start_Position",
    "End_Position",
    "Reference_Allele",
    "Tumor_Seq_Allele2",
    "Variant_Classification",
    "FILTER",
    "t_ref_count",
    "t_alt_count",
    "CLIN_SIG",
    "hotspot",
    "HGVSp_Short",
    "SIFT",
    "PolyPhen",
)


class AnnotatedMutation(BaseModel):
    model_config = ConfigDict(frozen=True)

    gene: str  # panel symbol
    file_symbol: str  # as written in the file
    chromosome: str
    position: int
    end: int
    classification: str
    protein_change: str | None
    label: Label
    clinvar: str | None  # the file's text
    sift: str | None
    polyphen: str | None
    ref_count: int | None
    alt_count: int | None


class AnnotatedSet(BaseModel):
    model_config = ConfigDict(frozen=True)

    usable: bool  # False: VCF, no usable gene/effect columns, or no PASS row
    reason: Reason | None
    mutations: tuple[AnnotatedMutation, ...]
    genes_seen: frozenset[str]  # any PASS row for the gene, silent included
    filtered_hits: frozenset[str]  # genes whose non-PASS row would have counted
    unreadable_genes: frozenset[str]  # a PASS row could be a hit but cannot be used
    notes: tuple[str, ...]


@cache
def gene_aliases() -> dict[str, str]:
    """Older gene symbol -> panel symbol, for the panel's tumour suppressors."""
    lines = [ln for ln in _data_text("gene_aliases_v1.tsv").splitlines() if ln and ln[0] != "#"]
    rows = (ln.split("\t") for ln in lines[1:])
    return {old: panel for old, panel in rows}


def label_of(classification: str, clin_sig: str, hotspot: str) -> Label | None:
    """How far a change can be trusted to be damaging; None for changes that are ignored."""
    terms = {"_".join(t.lower().split()) for t in re.split(r"[;,/&]", clin_sig)} - {""}
    if classification in BREAKING:
        return "uncertain" if terms and terms <= _BENIGN else "breaking"
    if classification not in NEEDS_LABEL:
        return None
    if any("conflicting" in t or "benign" in t for t in terms):
        return "uncertain"
    clinvar = bool(terms & _PATHOGENIC) and "uncertain_significance" not in terms
    if hotspot.strip() == "Y":
        return "clinvar_and_hotspot" if clinvar else "hotspot"
    return "clinvar" if clinvar else "uncertain"


def _whole_number(value: str) -> int | None:
    try:
        return int(value)
    except ValueError:
        return None


def _in_gene(gene: PanelGene, chromosome: str, position: int, end: int, flank: int) -> bool:
    return (
        chromosome == gene.chromosome and position <= gene.end + flank and end >= gene.start - flank
    )


def _read_counts(ref: str, alt: str) -> tuple[int | None, int | None]:
    """(ref, alt) counts; both None when there are no alt reads and no known ref reads either,
    since the depth is then unknown."""
    ref_count, alt_count = _count(ref), _count(alt)
    if alt_count is not None and alt_count < 1 and (ref_count is None or ref_count < 1):
        return None, None
    return ref_count, alt_count


def _unusable(reason: Reason) -> AnnotatedSet:
    return AnnotatedSet(
        usable=False,
        reason=reason,
        mutations=(),
        genes_seen=frozenset(),
        filtered_hits=frozenset(),
        unreadable_genes=frozenset(),
        notes=(),
    )


def _notes(
    outside: int, old_outside: int, no_symbol: int, unjudged: int, no_alt: int
) -> tuple[str, ...]:
    return tuple(
        f"Not used in the tumour suppressor check: {n} {'mutation' if n == 1 else 'mutations'} "
        f"{why}."
        for n, why in (
            (outside, "outside the gene the file names"),
            (old_outside, "under an older gene name, outside the panel gene it can refer to"),
            (no_symbol, "without a gene symbol, inside a panel tumour suppressor"),
            (unjudged, "with an effect Onca does not judge"),
            (no_alt, "with no supporting reads (alt count 0)"),
        )
        if n
    )


def read_annotated(path: Path, sample: str | None, *, build: GenomeBuild) -> AnnotatedSet:
    """Read the changes in panel tumour suppressors from a MAF (optionally gzipped).

    Indels, chromosome X and rows without read counts are kept, unlike in ``read_mutations``.
    Sample choice, build and damaged files are checked by that reader's own code.
    """
    with _open_text(path) as text:
        first_line = text.readline()
        text.seek(0)
        header_line, header_row = _to_maf_header(text)
        if _detect_format(path, first_line, header_line) == "vcf":
            return _unusable("vcf")
        _, chosen, stated = _read_maf(text, sample, header_row)
        _check_build(stated, build)
        text.seek(0)
        _to_maf_header(text)
        names, rows = _maf_rows(text, header_row)
    # `chosen` is None when the file has no sample column.
    rows = [r for r in rows if chosen is None or r["Tumor_Sample_Barcode"] == chosen]
    # dict.fromkeys: exact duplicates count once, in file order.
    unique = dict.fromkeys(tuple(r.get(c, "").strip() for c in _COLUMNS) for r in rows)
    values = [dict(zip(_COLUMNS, v, strict=True)) for v in unique]
    any_pass = any(v["FILTER"] in _MAF_FILTER_KEPT for v in values)
    # Empty columns, or effects in other words ("stop_gained"), say no more than missing ones.
    if not {"Hugo_Symbol", "Variant_Classification"} <= set(names) or (
        any_pass
        and not any(
            v["Hugo_Symbol"].lower() not in _NO_SYMBOL
            and v["Variant_Classification"] in _RECOGNISED
            for v in values
        )
    ):
        return _unusable("no_annotation")

    genes = {g.gene.upper(): g for g in gene_panel(build) if g.role == "tumour_suppressor"}
    aliases = gene_aliases()
    mutations: list[AnnotatedMutation] = []
    seen: set[str] = set()
    filtered: set[str] = set()
    unreadable: set[str] = set()
    outside = old_outside = no_symbol = unjudged = no_alt = 0
    for v in values:
        symbol = v["Hugo_Symbol"]
        nameless = symbol.lower() in _NO_SYMBOL or symbol.upper().startswith("ENSG")
        own_name = symbol.upper() in genes  # in any case; old names must match exactly
        gene = genes.get(symbol.upper() if own_name else aliases.get(symbol, "").upper())
        if gene is None and not nameless:
            continue
        kept = v["FILTER"] in _MAF_FILTER_KEPT
        chromosome = _strip_chr(v["Chromosome"])
        position = _whole_number(v["Start_Position"])
        if position is None:  # only a filtered row: _read_maf refuses any other
            continue
        end = _whole_number(v["End_Position"])
        if end is None or end < position:
            end = position + max(len(v["Reference_Allele"]), 1) - 1
        label = label_of(v["Variant_Classification"], v["CLIN_SIG"], v["hotspot"])
        ref_count, alt_count = _read_counts(v["t_ref_count"], v["t_alt_count"])
        no_reads = alt_count is not None and alt_count < 1
        filtered_hit = not kept and label not in {None, "uncertain"} and not no_reads
        could_be_hit = v["Variant_Classification"] not in _IGNORED
        if gene is None:  # no flank: the row may belong to a neighbouring gene
            inside = {g.gene for g in genes.values() if _in_gene(g, chromosome, position, end, 0)}
            if kept and could_be_hit:
                unreadable |= inside
                no_symbol += bool(inside)
            elif filtered_hit:
                filtered |= inside
            continue
        if not _in_gene(gene, chromosome, position, end, FLANK):
            if not kept:
                continue
            outside += own_name
            old_outside += not own_name
            # An old name can belong to another gene too, on another chromosome.
            if could_be_hit and (own_name or chromosome == gene.chromosome):
                unreadable.add(gene.gene)
            continue
        if not kept:
            if filtered_hit:
                filtered.add(gene.gene)
            continue
        seen.add(gene.gene)
        if v["Variant_Classification"] not in _RECOGNISED:
            unjudged += 1
            unreadable.add(gene.gene)
        if label is None:
            continue
        if no_reads:
            no_alt += 1
            continue
        text_of = {c: None if v[c] in _NO_VALUE else v[c] for c in _COLUMNS}
        mutations.append(
            AnnotatedMutation(
                gene=gene.gene,
                file_symbol=symbol,
                chromosome=chromosome,
                position=position,
                end=end,
                classification=v["Variant_Classification"],
                protein_change=text_of["HGVSp_Short"],
                label=label,
                clinvar=text_of["CLIN_SIG"],
                sift=text_of["SIFT"],
                polyphen=text_of["PolyPhen"],
                ref_count=ref_count,
                alt_count=alt_count,
            )
        )
    return AnnotatedSet(
        usable=any_pass,
        reason=None if any_pass else "no_passing_rows",
        mutations=tuple(mutations),
        genes_seen=frozenset(seen),
        filtered_hits=frozenset(filtered),
        unreadable_genes=frozenset(unreadable),
        notes=_notes(outside, old_outside, no_symbol, unjudged, no_alt),
    )
