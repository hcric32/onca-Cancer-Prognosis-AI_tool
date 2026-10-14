from onca.compare.regions import Span, match_regions, span_of


def amp(start: int, end: int, chrom: str = "11", kind: str = "amplification") -> Span:
    return Span(f"{kind}-{chrom}-{start}", kind, chrom, start, end)


def verdicts(a: list[Span], b: list[Span], f: float = 0.5) -> list[str]:
    return [m.verdict for m in match_regions(a, b, f)]


def test_span_of_reads_string_cells() -> None:
    row = {
        "region_id": "amplification-11-5",
        "type": "amplification",
        "chromosome": "11",
        "start": "5",
        "end": "14.0",
    }
    s = span_of(row)
    assert (s.start, s.end, s.length) == (5, 14, 10)


def test_identical_regions_are_shared() -> None:
    m = match_regions([amp(1, 100)], [amp(1, 100)], 0.5)
    assert [x.verdict for x in m] == ["shared"]
    assert m[0].cover_a == 1.0 and m[0].cover_b == 1.0


def test_overlap_exactly_at_the_fraction_counts() -> None:
    assert verdicts([amp(1, 100)], [amp(51, 150)]) == ["shared"]  # 50 of 100 each way


def test_overlap_just_below_is_partial() -> None:
    m = match_regions([amp(1, 100)], [amp(52, 151)], 0.5)  # 49 of 100
    assert m[0].verdict == "partly_overlapping" and m[0].cover_a == 0.49


def test_one_sided_cover_is_partial() -> None:
    # b sits wholly inside a but covers only 20% of it
    assert verdicts([amp(1, 100)], [amp(41, 60)]) == ["partly_overlapping"]


def test_no_overlap_is_only_in_each() -> None:
    assert verdicts([amp(1, 100)], [amp(201, 300)]) == ["only_a", "only_b"]


def test_adjacent_regions_do_not_overlap() -> None:
    assert verdicts([amp(1, 100)], [amp(101, 200)]) == ["only_a", "only_b"]


def test_one_region_against_two_pieces_is_shared_split() -> None:
    m = match_regions([amp(1, 100)], [amp(1, 40), amp(61, 100)], 0.5)
    assert [x.verdict for x in m] == ["shared_split"]
    assert m[0].cover_a == 0.8 and m[0].cover_b == 1.0
    assert len(m[0].a) == 1 and len(m[0].b) == 2


def test_type_and_chromosome_must_agree() -> None:
    a = [amp(1, 100)]
    assert verdicts(a, [amp(1, 100, kind="deep_deletion")]) == ["only_a", "only_b"]
    assert verdicts(a, [amp(1, 100, chrom="12")]) == ["only_a", "only_b"]


def test_empty_sides() -> None:
    assert match_regions([], [], 0.5) == []
    assert verdicts([amp(1, 100)], []) == ["only_a"]


def test_order_is_by_chromosome_then_start() -> None:
    a = [amp(500, 600, chrom="X"), amp(1, 100, chrom="2"), amp(1, 100, chrom="10")]
    m = match_regions(a, [], 0.5)
    assert [x.a[0].chromosome for x in m] == ["2", "10", "X"]


def test_swapping_sides_mirrors_the_result() -> None:
    a, b = [amp(1, 100), amp(300, 400)], [amp(52, 151)]
    ab, ba = match_regions(a, b, 0.5), match_regions(b, a, 0.5)
    flip = {"only_a": "only_b", "only_b": "only_a"}
    assert [flip.get(m.verdict, m.verdict) for m in ab] == [m.verdict for m in ba]
    assert [(m.cover_a, m.cover_b) for m in ab] == [(m.cover_b, m.cover_a) for m in ba]
