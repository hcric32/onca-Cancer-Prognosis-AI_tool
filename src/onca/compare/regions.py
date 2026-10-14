"""Match amplified and deep-deleted regions between two tumours by reciprocal overlap
(comparison spec §4). Each tumour was segmented separately, so boundaries never match exactly."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any, Literal

from onca.genome import CHROMOSOMES

RegionVerdict = Literal["shared", "shared_split", "partly_overlapping", "only_a", "only_b"]
_RANK = {c: i for i, c in enumerate(CHROMOSOMES)}


@dataclass(frozen=True)
class Span:
    region_id: str
    type: str
    chromosome: str
    start: int
    end: int

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def span_of(row: Mapping[str, Any]) -> Span:
    """A regions-table row (cells may be strings) as a Span."""
    return Span(
        str(row["region_id"]),
        str(row["type"]),
        str(row["chromosome"]),
        int(float(row["start"])),
        int(float(row["end"])),
    )


@dataclass(frozen=True)
class RegionMatch:
    verdict: RegionVerdict
    a: tuple[Span, ...]
    b: tuple[Span, ...]
    cover_a: float | None  # share of the a-side regions' length that the b side overlaps
    cover_b: float | None


def _overlap(x: Span, y: Span) -> int:
    if x.type != y.type or x.chromosome != y.chromosome:
        return 0
    return max(0, min(x.end, y.end) - max(x.start, y.start) + 1)


def _order(s: Span) -> tuple[int, str, int]:
    return (_RANK.get(s.chromosome, len(_RANK)), s.chromosome, s.start)


def match_regions(a: Sequence[Span], b: Sequence[Span], min_overlap: float) -> list[RegionMatch]:
    """Group regions that overlap (same type, same chromosome) into matches. A group is shared
    when the overlap covers at least `min_overlap` of each side's total length; a group of more
    than two regions that meets it is shared_split; otherwise it is partly_overlapping."""
    nodes: list[tuple[str, Span]] = [("a", s) for s in a] + [("b", s) for s in b]
    parent = list(range(len(nodes)))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, (side_i, s) in enumerate(nodes):
        for j in range(i + 1, len(nodes)):
            side_j, t = nodes[j]
            if side_i != side_j and _overlap(s, t) > 0:
                parent[find(i)] = find(j)

    groups: dict[int, list[tuple[str, Span]]] = {}
    for i, node in enumerate(nodes):
        groups.setdefault(find(i), []).append(node)

    out: list[RegionMatch] = []
    for members in groups.values():
        in_a = tuple(sorted((s for side, s in members if side == "a"), key=_order))
        in_b = tuple(sorted((s for side, s in members if side == "b"), key=_order))
        if not in_b:
            out.append(RegionMatch("only_a", in_a, (), None, None))
            continue
        if not in_a:
            out.append(RegionMatch("only_b", (), in_b, None, None))
            continue
        shared_bp = sum(_overlap(x, y) for x in in_a for y in in_b)
        cover_a = shared_bp / sum(s.length for s in in_a)
        cover_b = shared_bp / sum(s.length for s in in_b)
        if cover_a >= min_overlap and cover_b >= min_overlap:
            verdict: RegionVerdict = (
                "shared" if len(in_a) == 1 and len(in_b) == 1 else "shared_split"
            )
        else:
            verdict = "partly_overlapping"
        out.append(RegionMatch(verdict, in_a, in_b, cover_a, cover_b))
    out.sort(key=lambda m: (_order((m.a or m.b)[0]), m.verdict))
    return out
