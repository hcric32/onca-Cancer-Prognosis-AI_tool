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
    # For a partly overlapping region left over when its neighbour's match was settled: the
    # other tumour's regions it overlaps, which already belong to that match. That side is
    # then empty in this match, so every region still gets one verdict.
    matched_elsewhere: tuple[Span, ...] = ()


def _overlap(x: Span, y: Span) -> int:
    if x.type != y.type or x.chromosome != y.chromosome:
        return 0
    return max(0, min(x.end, y.end) - max(x.start, y.start) + 1)


def _order(s: Span) -> tuple[int, str, int]:
    return (_RANK.get(s.chromosome, len(_RANK)), s.chromosome, s.start)


def _covers(a: Sequence[Span], b: Sequence[Span]) -> tuple[float, float]:
    """Share of each side's total length that the other side overlaps."""
    shared_bp = sum(_overlap(x, y) for x in a for y in b)
    return shared_bp / sum(s.length for s in a), shared_bp / sum(s.length for s in b)


def _reciprocal_pairs(
    a: Sequence[Span], b: Sequence[Span], min_overlap: float
) -> list[tuple[Span, Span]]:
    """One-to-one pairs that each meet the overlap rule on their own, best overlap first, each
    region used once. The order does not depend on which tumour is a."""
    good = [
        (x, y) for x in a for y in b if _overlap(x, y) > 0 and min(_covers([x], [y])) >= min_overlap
    ]
    good.sort(
        key=lambda p: (
            -min(_covers([p[0]], [p[1]])),
            min(p[0].start, p[1].start),
            max(p[0].start, p[1].start),
        )
    )
    out: list[tuple[Span, Span]] = []
    for x, y in good:
        if all(x is not u and y is not v for u, v in out):
            out.append((x, y))
    return out


def _groups(
    a: Sequence[Span], b: Sequence[Span]
) -> list[tuple[tuple[Span, ...], tuple[Span, ...]]]:
    """The regions of both sides, joined whenever two of them overlap at all."""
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
    return [
        (
            tuple(sorted((s for side, s in members if side == "a"), key=_order)),
            tuple(sorted((s for side, s in members if side == "b"), key=_order)),
        )
        for members in groups.values()
    ]


def match_regions(a: Sequence[Span], b: Sequence[Span], min_overlap: float) -> list[RegionMatch]:
    """Group regions that overlap (same type, same chromosome) into matches. A group is shared
    when the overlap covers at least `min_overlap` of each side's total length; a group of more
    than two regions that meets it is shared_split. When a larger group misses it, any two
    regions in it that meet the rule on their own are shared, and the rest are matched again;
    whatever overlaps by less is partly_overlapping."""
    out: list[RegionMatch] = []
    todo = _groups(a, b)
    settled: list[tuple[Span, Span]] = []
    while todo:
        in_a, in_b = todo.pop()
        if not in_a or not in_b:
            mine = in_a or in_b
            taken = [p[1] if in_a else p[0] for p in settled]
            touched = tuple(sorted((t for t in taken if _overlap(mine[0], t) > 0), key=_order))
            if touched:
                near, far = _covers(mine, touched)
                covers = (near, far) if in_a else (far, near)
                out.append(RegionMatch("partly_overlapping", in_a, in_b, *covers, touched))
            else:
                out.append(RegionMatch("only_a" if in_a else "only_b", in_a, in_b, None, None))
            continue
        cover_a, cover_b = _covers(in_a, in_b)
        one_to_one = len(in_a) == 1 and len(in_b) == 1
        if cover_a >= min_overlap and cover_b >= min_overlap:
            verdict: RegionVerdict = "shared" if one_to_one else "shared_split"
            out.append(RegionMatch(verdict, in_a, in_b, cover_a, cover_b))
            continue
        pairs = [] if one_to_one else _reciprocal_pairs(in_a, in_b, min_overlap)
        if not pairs:
            out.append(RegionMatch("partly_overlapping", in_a, in_b, cover_a, cover_b))
            continue
        for x, y in pairs:
            out.append(RegionMatch("shared", (x,), (y,), *_covers([x], [y])))
        settled += pairs
        todo += _groups(
            [s for s in in_a if all(s is not x for x, _ in pairs)],
            [s for s in in_b if all(s is not y for _, y in pairs)],
        )
    out.sort(key=lambda m: (_order((m.a or m.b)[0]), m.verdict))
    return out
