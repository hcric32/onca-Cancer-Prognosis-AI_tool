from pathlib import Path

from onca.compare.difference import difference_rows, intervals
from onca.compare.tumourset import load_tumour_set
from tests.compare.helpers import analysed, base_specs


def test_intervals_cut_at_every_breakpoint_of_either() -> None:
    a = [(1, 100, 2.0), (101, 200, 3.0)]
    b = [(1, 150, 2.0), (151, 200, 1.0)]
    assert intervals(a, b) == [
        (1, 100, 2.0, 2.0),
        (101, 150, 3.0, 2.0),
        (151, 200, 3.0, 1.0),
    ]


def test_intervals_keep_gaps_as_missing() -> None:
    a = [(1, 100, 2.0)]
    b = [(51, 150, 4.0)]
    assert intervals(a, b) == [(1, 50, 2.0, None), (51, 100, 2.0, 4.0), (101, 150, None, 4.0)]


def test_intervals_skip_stretches_neither_measured() -> None:
    assert intervals([(1, 10, 2.0)], [(21, 30, 2.0)]) == [(1, 10, 2.0, None), (21, 30, None, 2.0)]
    assert intervals([], []) == []


def test_a_tumour_against_itself_has_zero_difference(tmp_path: Path) -> None:
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("b", analysed(tmp_path, "b"))], None, False
    )
    rows = difference_rows(*ts.pairs()[0])
    assert rows and all(r["difference"] == 0.0 for r in rows)
    assert {r["a"] for r in rows} == {"a"} and {r["b"] for r in rows} == {"b"}


def test_a_doubled_genome_does_not_differ_everywhere(tmp_path: Path) -> None:
    doubled = [(c, s, e, t * 2, ma * 2, mi * 2) for c, s, e, t, ma, mi in base_specs()]  # type: ignore[operator]
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("d", analysed(tmp_path, "d", doubled))], None, False
    )
    a, d = ts.pairs()[0]
    assert (a.baseline(), d.baseline()) == (2, 4)
    rows = difference_rows(a, d)
    flat = [r for r in rows if r["a_cn"] == 2.0]
    assert flat and all(r["difference"] == 0.0 for r in flat)
    amp = next(r for r in rows if r["a_cn"] == 10.0)
    assert (amp["a_relative"], amp["b_relative"], amp["difference"]) == (8.0, 16.0, 8.0)


def test_rows_follow_chromosome_order(tmp_path: Path) -> None:
    ts = load_tumour_set(
        [("a", analysed(tmp_path, "a")), ("b", analysed(tmp_path, "b"))], None, False
    )
    chroms = [r["chromosome"] for r in difference_rows(*ts.pairs()[0])]
    assert chroms.index("2") < chroms.index("10") < chroms.index("X")
