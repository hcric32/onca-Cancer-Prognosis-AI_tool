"""Independent recount of the two-hit answers, for check H1.

Written only from sections 5-7 of docs/superpowers/specs/2026-12-25-onca-two-hit-check-design.md
("the design"), by an agent that had not read Onca's version. Imports nothing from the project.

Inputs of ``recount``
---------------------
maf_rows : one tumour's rows, every cell as text, under the original MAF column names. Pass the
    filtered rows too. Read here: Hugo_Symbol, Variant_Classification, Chromosome, Start_Position,
    End_Position, Reference_Allele, FILTER, CLIN_SIG, hotspot, t_ref_count, t_alt_count.
    Without Hugo_Symbol or Variant_Classification no mutation can be judged; the other columns may
    be absent.
segments : chromosome, start, end, total, minor. Bases are 1-based and both ends are included, so
    a segment ending at 100 touches one starting at 101. ``minor`` is the smaller allele's copy
    number; it, or the whole column, may be missing. Pass the whole genome, not only the genes'
    segments, because the 80% rule needs it.
purity : tumour share between 0 and 1, or None. Anything else counts as not known.
genes : gene, chromosome, start, end (1-based, both ends included), aliases (list of old names).

input_fails : True when Onca's input-quality check failed for this tumour.

The assay is taken to be an exome and all positions GRCh37; neither is checked. The input-quality
check is not repeated either: pass its result as ``input_fails``.

Output: one row per row of ``genes``, in the same order, with columns gene and answer.
"""

from __future__ import annotations

import math
import re
from collections.abc import Iterable
from typing import Any, NamedTuple

import pandas as pd

BREAKING = {
    "Nonsense_Mutation",
    "Frame_Shift_Del",
    "Frame_Shift_Ins",
    "Splice_Site",
    "Translation_Start_Site",
}
NEEDS_LABEL = {"Missense_Mutation", "In_Frame_Del", "In_Frame_Ins", "Nonstop_Mutation"}
# Effects with no part in any answer. A word in none of the three lists is an unknown effect.
IGNORED = {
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
PASSING = {"PASS", ".", "", "NA"}
AUTOSOMES = {str(n) for n in range(1, 23)}
# What a file writes in place of a gene symbol: nothing, a placeholder, or only an Ensembl id.
NO_SYMBOL = re.compile(r"|[.-]|unknown|na|n/a|none|nan|null|ENS[A-Z]*\d+(\.\d+)?", re.IGNORECASE)

LOW = 0.5  # copies: below this a total is "deleted" and a minor allele is "lost"
FLANK = 5_000  # bases either side of the gene
EVENT_GAP = 10  # bases between rows of one event
NORMAL_COPIES_LEFT = 0.75  # upper end of m / T below this: some remaining copies look normal
Z95 = 1.959963984540054


class Segment(NamedTuple):
    start: int
    end: int
    total: float
    minor: float | None

    @property
    def loh(self) -> bool:
        return self.minor is not None and self.minor < LOW and self.total >= LOW


class Mutation(NamedTuple):
    chrom: str
    start: int | None
    end: int | None
    kind: str  # "counted", "uncertain" or "unknown"
    supported: bool  # False when reads cover the place and none shows the change
    alt: int | None  # both read counts are None when the depth is not known
    depth: int | None


def _text(value: Any) -> str:
    return "" if value is None or value != value else str(value).strip()


def _number(value: Any) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def _whole(value: Any) -> int | None:
    number = _number(value)
    return int(number) if number is not None and number >= 0 and number == int(number) else None


def _chrom(value: Any) -> str:
    text = re.sub(r"^chr", "", _text(value), flags=re.IGNORECASE).upper()
    text = text.removesuffix(".0")
    return {"23": "X", "24": "Y"}.get(text, text)


def wilson_upper(hits: int, n: int) -> float:
    """Upper end of the 95% Wilson score range of hits / n."""
    share, z2 = hits / n, Z95 * Z95
    half = Z95 * math.sqrt(share * (1 - share) / n + z2 / (4 * n * n))
    return (share + z2 / (2 * n) + half) / (1 + z2 / n)


def _kind(effect: str, clin_sig: str, hotspot: str) -> str:
    """Whether a row is a counted, uncertain or unknown change (ignored ones never get here)."""
    split = (t.strip().lower().replace(" ", "_") for t in re.split(r"[;,/&]", clin_sig))
    terms = {t for t in split if t}
    if effect in BREAKING:
        only_benign = bool(terms) and terms <= {"benign", "likely_benign"}
        return "uncertain" if only_benign else "counted"
    if effect not in NEEDS_LABEL:
        return "unknown"
    if any("conflicting" in t or "benign" in t for t in terms):
        return "uncertain"
    clinvar = bool(terms & {"pathogenic", "likely_pathogenic"})
    if hotspot == "Y" or (clinvar and "uncertain_significance" not in terms):
        return "counted"
    return "uncertain"


def _read_maf(
    maf: pd.DataFrame, panel_names: set[str], old_names: set[str]
) -> tuple[dict[str, list[Mutation]], bool]:
    """Passing mutations that could matter, and whether mutations can be judged at all.

    The keys are "own:" and a panel name in capitals, "old:" and an older name as written, and
    "none" for rows without a gene symbol.
    """
    found: dict[str, list[Mutation]] = {}
    if "Hugo_Symbol" not in maf or "Variant_Classification" not in maf:
        return found, False
    if "FILTER" in maf:
        maf = maf[[_text(v) in PASSING for v in maf["FILTER"].tolist()]]
    if maf.empty:
        return found, False
    keys = []
    for name in map(_text, maf["Hugo_Symbol"].tolist()):
        if name.upper() in panel_names:
            keys.append("own:" + name.upper())
        elif name in old_names:
            keys.append("old:" + name)
        else:
            keys.append("none" if NO_SYMBOL.fullmatch(name) else "")
    maf = maf[[key != "" for key in keys]]
    keys = [key for key in keys if key]

    def column(name: str) -> list[Any]:
        return maf[name].tolist() if name in maf else [None] * len(maf)

    for key, effect, chrom, start, end, allele, clin_sig, hotspot, ref, alt in zip(
        keys,
        column("Variant_Classification"),
        column("Chromosome"),
        column("Start_Position"),
        column("End_Position"),
        column("Reference_Allele"),
        column("CLIN_SIG"),
        column("hotspot"),
        column("t_ref_count"),
        column("t_alt_count"),
        strict=True,
    ):
        effect = _text(effect)
        if effect in IGNORED:
            continue
        n_ref, n_alt = _whole(ref), _whole(alt)
        depth = None if n_ref is None or n_alt is None else (n_ref + n_alt) or None
        first, last = _whole(start), _whole(end)
        if first is not None and (last is None or last < first):
            last = first + max(len(_text(allele)), 1) - 1
        kind = _kind(effect, _text(clin_sig), _text(hotspot))
        supported = not (n_alt == 0 and n_ref)
        found.setdefault(key, []).append(
            Mutation(_chrom(chrom), first, last, kind, supported, n_alt if depth else None, depth)
        )
    return found, True


def _read_segments(segments: pd.DataFrame) -> tuple[dict[str, list[Segment]], bool]:
    """Segments with a known total, by chromosome, and whether 80% has known alleles.

    The 80% is of the summed length of every segment on chromosomes 1-22.
    """
    by_chrom: dict[str, list[Segment]] = {}
    covered = known = 0
    minors = segments["minor"].tolist() if "minor" in segments else [None] * len(segments)
    for chrom, start, end, total, minor in zip(
        segments["chromosome"].tolist(),
        segments["start"].tolist(),
        segments["end"].tolist(),
        segments["total"].tolist(),
        minors,
        strict=True,
    ):
        first, last, copies, low = _whole(start), _whole(end), _number(total), _number(minor)
        if first is None or last is None:
            continue
        where = _chrom(chrom)
        if where in AUTOSOMES:
            covered += last - first + 1
            if copies is not None and low is not None:
                known += last - first + 1
        if copies is not None:
            by_chrom.setdefault(where, []).append(Segment(first, last, copies, low))
    for found in by_chrom.values():
        found.sort(key=lambda s: (s.start, s.end))
    return by_chrom, covered > 0 and 5 * known >= 4 * covered


def _covers(segments: Iterable[Segment], start: int, end: int) -> bool:
    """Whether the segments, sorted by start, cover every base from start to end."""
    reached = start - 1
    for s in segments:
        if s.start > reached + 1:
            break
        reached = max(reached, s.end)
    return reached >= end


def _copy_state(segments: list[Segment], start: int, end: int, alleles_known: bool) -> str:
    """The first matching row of the design's copy-number table."""
    gone = [s for s in segments if s.total < LOW]
    if gone:
        return "deleted" if _covers(gone, start, end) else "partly deleted"
    if any(s.loh for s in segments):
        return "copy lost" if alleles_known else "unknown"
    with_alleles = [s for s in segments if s.minor is not None]
    return "no copy lost" if _covers(with_alleles, start, end) else "unknown"


def _events(rows: list[Mutation]) -> list[list[Mutation]]:
    """Rows starting within 10 bases of the furthest end so far are one event."""
    events: list[list[Mutation]] = []
    furthest = 0
    for m in sorted(rows, key=lambda m: (m.start, m.end)):
        if events and m.start - furthest <= EVENT_GAP:
            events[-1].append(m)
            furthest = max(furthest, m.end)
        else:
            events.append([m])
            furthest = m.end
    return events


def _touches(m: Mutation, chrom: str, start: int, end: int) -> bool:
    """Whether any part of the mutation lies between start and end."""
    return m.chrom == chrom and m.start is not None and m.start <= end and m.end >= start


def _some_copies_normal(m: Mutation, total: float, purity: float | None) -> bool:
    """The design's test of whether some remaining copies are normal; False if it can't be done."""
    if purity is None or m.alt is None or m.depth is None:
        return False
    copies_per_share = (purity * total + 2 * (1 - purity)) / purity
    return wilson_upper(m.alt, m.depth) * copies_per_share / total < NORMAL_COPIES_LEFT


def _hit_in_loh(
    event: list[Mutation], segments: list[Segment], start: int, end: int, purity: float | None
) -> bool:
    """Whether a counted event lies in the LOH and may be on every remaining copy."""
    inside: list[tuple[Mutation, float]] = []
    for m in event:
        if m.kind != "counted":
            continue
        place = min(max(m.start, start), end)  # a flank row takes the nearest gene end
        totals = [s.total for s in segments if s.loh and s.start <= place <= s.end]
        if totals:
            inside.append((m, totals[0]))
    if not inside:
        return False
    row, total = max(inside, key=lambda pair: pair[0].depth or 0)
    return not _some_copies_normal(row, total, purity)


def _answer(
    segments: list[Segment],
    start: int,
    end: int,
    rows: list[Mutation],
    cannot_judge: bool,
    alleles_known: bool,
    purity: float | None,
) -> str:
    """The first matching row of the design's answer table, for a gene that is not on X."""
    state = _copy_state(segments, start, end, alleles_known)
    if state == "deleted":
        return "two_hits"
    if state == "partly deleted":
        return "likely"
    lost = state == "copy lost"
    events = _events(rows)
    counted = [e for e in events if any(m.kind == "counted" for m in e)]
    if lost and any(_hit_in_loh(e, segments, start, end, purity) for e in counted):
        return "likely"
    if (lost and counted) or len(counted) >= 2:
        return "possible"
    if (lost and events) or len(events) >= 2:
        return "uncertain"
    if state == "unknown" or cannot_judge:
        return "cant_tell"
    return "one_hit" if lost or counted else "no_hit"


def recount(
    maf_rows: pd.DataFrame,
    segments: pd.DataFrame,
    purity: float | None,
    genes: pd.DataFrame,
    input_fails: bool = False,
) -> pd.DataFrame:
    """Two-hit answer for every gene of one tumour. Inputs are described at the top of the file."""
    share = _number(purity)
    if share is not None and not 0 < share <= 1:
        share = None
    panel = [
        (str(gene), _chrom(chrom), int(start), int(end), list(old) if old is not None else [])
        for gene, chrom, start, end, old in zip(
            genes["gene"].tolist(),
            genes["chromosome"].tolist(),
            genes["start"].tolist(),
            genes["end"].tolist(),
            genes["aliases"].tolist(),
            strict=True,
        )
    ]
    panel_names = {gene.upper() for gene, *_ in panel}
    old_names = {name for *_, old in panel for name in old}
    mutations, can_judge = _read_maf(maf_rows, panel_names, old_names)
    by_chrom, alleles_known = _read_segments(segments)

    answers = []
    for gene, chrom, start, end, old in panel:
        if chrom == "X":
            answers.append("cant_tell")
            continue
        rows: list[Mutation] = []
        # A row without a gene symbol inside the gene itself could be a hit in it.
        cannot_judge = not can_judge or any(
            _touches(m, chrom, start, end) for m in mutations.get("none", ())
        )
        own = "own:" + gene.upper()
        for key in dict.fromkeys((own, *("old:" + name for name in old))):
            for m in mutations.get(key, ()):
                if key != own and m.chrom not in (chrom, ""):
                    continue  # an older name on another chromosome is another gene's
                if m.kind == "unknown" or not _touches(m, chrom, start - FLANK, end + FLANK):
                    cannot_judge = True
                elif m.supported:
                    rows.append(m)
        here = [s for s in by_chrom.get(chrom, ()) if s.start <= end and s.end >= start]
        answer = _answer(here, start, end, rows, cannot_judge, alleles_known, share)
        answers.append("cant_tell" if input_fails and answer == "no_hit" else answer)
    return pd.DataFrame({"gene": genes["gene"].tolist(), "answer": answers})
