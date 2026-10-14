import shutil
from pathlib import Path

import pytest

from onca.compare.tumourset import (
    CompareError,
    load_set_file,
    load_tumour_set,
    parse_specs,
)
from onca.genome import GenomeBuild
from tests.compare.helpers import analysed


def test_label_defaults_to_the_folder_name(tmp_path: Path) -> None:
    p = analysed(tmp_path, "primary")
    assert parse_specs([str(p)]) == [("primary", p)]


def test_label_can_be_given(tmp_path: Path) -> None:
    p = analysed(tmp_path, "run7")
    assert parse_specs([f"met={p}"]) == [("met", p)]


def test_loads_two_tumours_and_pairs_them(tmp_path: Path) -> None:
    a, b = analysed(tmp_path, "a"), analysed(tmp_path, "b")
    ts = load_tumour_set([("a", a), ("b", b)], baseline=None, related=False)
    assert [t.label for t in ts.tumours] == ["a", "b"]
    assert [(x.label, y.label) for x, y in ts.pairs()] == [("a", "b")]
    assert ts.tumours[0].baseline() == 2
    assert "wgd" in ts.tumours[0].findings()


def test_baseline_pairs_every_other_tumour_with_it(tmp_path: Path) -> None:
    paths = [(n, analysed(tmp_path, n)) for n in ("p", "m1", "m2")]
    ts = load_tumour_set(paths, baseline="m1", related=True)
    assert [(x.label, y.label) for x, y in ts.pairs()] == [("m1", "p"), ("m1", "m2")]


def test_without_baseline_every_pair_is_compared(tmp_path: Path) -> None:
    paths = [(n, analysed(tmp_path, n)) for n in ("a", "b", "c")]
    ts = load_tumour_set(paths, baseline=None, related=False)
    assert [(x.label, y.label) for x, y in ts.pairs()] == [("a", "b"), ("a", "c"), ("b", "c")]


def test_fewer_than_two_is_refused(tmp_path: Path) -> None:
    with pytest.raises(CompareError, match="at least two"):
        load_tumour_set([("a", analysed(tmp_path, "a"))], None, False)


def test_duplicate_labels_are_refused(tmp_path: Path) -> None:
    a, b = analysed(tmp_path, "a"), analysed(tmp_path, "b")
    with pytest.raises(CompareError, match="both labelled x"):
        load_tumour_set([("x", a), ("x", b)], None, False)


def test_unknown_baseline_lists_the_labels(tmp_path: Path) -> None:
    a, b = analysed(tmp_path, "a"), analysed(tmp_path, "b")
    with pytest.raises(CompareError, match="a, b"):
        load_tumour_set([("a", a), ("b", b)], "primary", False)


@pytest.mark.parametrize("label", ["", " a", "a=b", "a/b", "x" * 41, "café"])
def test_odd_labels_are_refused(tmp_path: Path, label: str) -> None:
    a, b = analysed(tmp_path, "a"), analysed(tmp_path, "b")
    with pytest.raises(CompareError, match="label"):
        load_tumour_set([(label, a), ("b", b)], None, False)


def test_different_builds_are_refused(tmp_path: Path) -> None:
    a = analysed(tmp_path, "a")
    b = analysed(tmp_path, "b", build=GenomeBuild.GRCH37)
    with pytest.raises(CompareError, match=r"hg38.*hg19|hg19.*hg38"):
        load_tumour_set([("a", a), ("b", b)], None, False)


def test_missing_evidence_names_the_tumour_and_the_command(tmp_path: Path) -> None:
    a, b = analysed(tmp_path, "a"), analysed(tmp_path, "b")
    shutil.rmtree(b.parent / "evidence")
    with pytest.raises(CompareError) as e:
        load_tumour_set([("a", a), ("b", b)], None, False)
    assert str(e.value).startswith("b: ") and "onca evidence build" in str(e.value)


def test_missing_results_names_the_tumour(tmp_path: Path) -> None:
    a = analysed(tmp_path, "a")
    with pytest.raises(CompareError, match=r"^gone: "):
        load_tumour_set([("a", a), ("gone", tmp_path / "gone" / "results.json")], None, False)


def test_set_file_gives_labels_baseline_and_relation(tmp_path: Path) -> None:
    analysed(tmp_path, "p")
    analysed(tmp_path, "m")
    f = tmp_path / "cmp.toml"
    f.write_text(
        'related = true\nbaseline = "primary"\n'
        '[[tumour]]\nlabel = "primary"\nresults = "p/results.json"\n'
        '[[tumour]]\nlabel = "met"\nresults = "m/results.json"\n',
        encoding="utf-8",
    )
    specs, baseline, related = load_set_file(f)
    assert specs == [
        ("primary", tmp_path / "p" / "results.json"),
        ("met", tmp_path / "m" / "results.json"),
    ]
    assert baseline == "primary" and related is True


def test_set_file_problems_are_plain(tmp_path: Path) -> None:
    f = tmp_path / "cmp.toml"
    f.write_text("[[tumour]]\nlabel = 'a'\n", encoding="utf-8")
    with pytest.raises(CompareError, match="results"):
        load_set_file(f)
    f.write_text("not toml =", encoding="utf-8")
    with pytest.raises(CompareError, match=r"cmp.toml"):
        load_set_file(f)
