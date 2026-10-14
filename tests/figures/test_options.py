from pathlib import Path

import pytest

from onca.figures.options import (
    OPTIONS,
    OptionError,
    load_style_file,
    parse_chromosomes,
    parse_option_set,
    resolve_options,
)
from onca.figures.theme import DEFAULTS


def test_every_option_has_a_default_and_every_default_an_option() -> None:
    assert set(OPTIONS) == set(DEFAULTS)
    assert all(k.startswith("fig.") for k in OPTIONS)


def test_defaults_resolve_to_typed_values() -> None:
    o = resolve_options({}, {})
    assert o["fig.cn_cap"] == 8.0
    assert o["fig.max_gene_labels"] == 6 and isinstance(o["fig.max_gene_labels"], int)
    assert o["fig.show_allele_track"] is True
    assert o["fig.genes"] == "altered"
    assert o["fig.chromosomes"] == tuple([str(i) for i in range(1, 23)] + ["X"])
    assert str(o["fig.colours.loss"]).startswith("#")


def test_set_overrides_style_overrides_defaults() -> None:
    o = resolve_options({"fig.cn_cap": 6, "fig.title": "House"}, {"fig.cn_cap": "5"})
    assert o["fig.cn_cap"] == 5.0 and o["fig.title"] == "House"


@pytest.mark.parametrize(
    ("key", "raw", "fragment"),
    [
        ("fig.cn_cap", "1", "between"),
        ("fig.cn_cap", "lots", "must be a number"),
        ("fig.colours.loss", "blue", "#rrggbb"),
        ("fig.genes", "most", "one of"),
        ("fig.show_allele_track", "maybe", "true or false"),
        ("fig.chromosomes", "1-30", "chromosome"),
        ("fig.title", "x" * 200, "at most"),
        ("fig.title", "café", "plain"),
    ],
)
def test_bad_values_are_refused_before_drawing(key: str, raw: str, fragment: str) -> None:
    with pytest.raises(OptionError) as e:
        resolve_options({}, {key: raw})
    assert fragment in " ".join(e.value.problems)


def test_unknown_key_suggests_the_closest() -> None:
    with pytest.raises(OptionError) as e:
        resolve_options({}, {"fig.cn_capp": "6"})
    assert "fig.cn_cap" in " ".join(e.value.problems)


def test_parse_chromosomes_orders_and_dedupes() -> None:
    assert parse_chromosomes("X,3,1-2,2") == ("1", "2", "3", "X")
    assert parse_chromosomes("chr7") == ("7",)


def test_style_file_flattens_tables(tmp_path: Path) -> None:
    p = tmp_path / "lab.toml"
    p.write_text('[fig]\ncn_cap = 6\n[fig.colours]\nloss = "#112233"\n', encoding="utf-8")
    assert load_style_file(p) == {"fig.cn_cap": 6, "fig.colours.loss": "#112233"}


def test_bad_style_file_is_a_clean_error(tmp_path: Path) -> None:
    p = tmp_path / "bad.toml"
    p.write_text("[fig\n", encoding="utf-8")
    with pytest.raises(OptionError) as e:
        load_style_file(p)
    assert "bad.toml" in " ".join(e.value.problems)


def test_parse_option_set() -> None:
    assert parse_option_set(["fig.cn_cap=6", "fig.title = My tumour"]) == {
        "fig.cn_cap": "6",
        "fig.title": "My tumour",
    }
    with pytest.raises(OptionError):
        parse_option_set(["fig.cn_cap"])


def test_max_tumours_option() -> None:
    assert resolve_options({}, {})["fig.max_tumours"] == 6
    assert resolve_options({}, {"fig.max_tumours": "3"})["fig.max_tumours"] == 3
    with pytest.raises(OptionError, match="between 2 and 12"):
        resolve_options({}, {"fig.max_tumours": "1"})
