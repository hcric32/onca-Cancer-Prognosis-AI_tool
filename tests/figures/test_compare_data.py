import shutil
from pathlib import Path

import pytest

from onca.annotation import arms
from onca.compare.output import build_comparison, write_comparison
from onca.compare.output import comparison_tables as tables_of
from onca.compare.tumourset import load_tumour_set
from onca.figures.compare_data import (
    comparison_chromosome,
    comparison_tables,
    is_comparison,
    load_comparison_input,
)
from onca.figures.data import FigureError
from onca.figures.options import resolve_options
from onca.genome import GenomeBuild, chromosome_length
from tests.compare.helpers import analysed, base_specs
from tests.helpers import drop_checksums

OPTS = resolve_options({}, {})


def written(tmp_path: Path, specs_by_label: dict[str, object], baseline: str | None = None) -> Path:
    paths = [(label, analysed(tmp_path, label, specs)) for label, specs in specs_by_label.items()]  # type: ignore[arg-type]
    ts = load_tumour_set(paths, baseline, True)
    cf = build_comparison(ts, {"compare.region_overlap": 0.5})
    return write_comparison(cf, tables_of(cf, ts), tmp_path / "cmp")


def no_amp() -> list[object]:
    n = chromosome_length(GenomeBuild.GRCH38, "11")
    return [s for s in base_specs() if s[0] != "11"] + [("11", 1, n, 2.0, 1.0, 1.0)]


def test_detects_a_comparison_file(tmp_path: Path) -> None:
    path = written(tmp_path, {"p": None, "m": None})
    assert is_comparison(path)
    assert not is_comparison(tmp_path / "p" / "results.json")
    bad = tmp_path / "bad.json"
    bad.write_text("{", encoding="utf-8")
    assert not is_comparison(bad)


def test_tables_stack_one_set_per_tumour(tmp_path: Path) -> None:
    path = written(tmp_path, {"p": None, "m": no_amp()}, baseline="p")
    t = comparison_tables(load_comparison_input(path, OPTS), OPTS)
    assert t.labels == ("p", "m") and t.baseline == "p"
    assert set(t.per_tumour) == {"p", "m"}
    assert {r["label"] for r in t.arms} == {"p", "m"}
    assert not any(r["differs"] for r in t.arms)
    region = next(r for r in t.regions if r["type"] == "amplification")
    assert (region["label"], region["verdict"]) == ("p", "only_in")
    assert "only in p" in region["tooltip"]
    ccnd1 = [g for g in t.genes if g["symbol"] == "CCND1"]
    assert {g["label"] for g in ccnd1} == {"p", "m"} and {g["verdict"] for g in ccnd1} == {
        "only_in"
    }
    diff = t.difference["p vs m"]
    assert [d for d in diff if d["sign"] == "lower"] and all(
        d["difference"] is not None for d in diff
    )
    assert any("segmented separately" in c for c in t.caveats)


def test_a_moved_tumour_is_reported_plainly(tmp_path: Path) -> None:
    path = written(tmp_path, {"p": None, "m": None})
    shutil.rmtree(tmp_path / "m")
    with pytest.raises(FigureError) as e:
        load_comparison_input(path, OPTS)
    assert e.value.kind == "stale" and "m" in str(e.value) and "onca compare" in str(e.value)


def test_changed_results_are_refused(tmp_path: Path) -> None:
    path = written(tmp_path, {"p": None, "m": None})
    analysed(tmp_path, "m", no_amp())  # re-analysed after the comparison was made
    with pytest.raises(FigureError) as e:
        load_comparison_input(path, OPTS)
    assert e.value.kind == "stale" and "re-run `onca compare`" in str(e.value)


def test_too_many_tumours_for_a_stacked_figure(tmp_path: Path) -> None:
    path = written(tmp_path, {"a": None, "b": None, "c": None})
    with pytest.raises(FigureError) as e:
        load_comparison_input(path, resolve_options({}, {"fig.max_tumours": "2"}))
    assert (
        e.value.kind == "cap" and "3 tumours" in str(e.value) and "fig.max_tumours" in str(e.value)
    )


def test_zoom_takes_a_chromosome_only() -> None:
    assert comparison_chromosome("chr11") == "11"
    assert comparison_chromosome("x") == "X"
    with pytest.raises(FigureError, match="belongs to one tumour"):
        comparison_chromosome("region:amplification-11-69000001")
    with pytest.raises(FigureError, match="chr"):
        comparison_chromosome("chr99")


def test_two_tumours_with_no_regions_give_empty_tables(tmp_path: Path) -> None:
    flat = [s for s in base_specs() if s[0] not in ("9", "11")] + [
        (c, 1, chromosome_length(GenomeBuild.GRCH38, c), 2.0, 1.0, 1.0) for c in ("9", "11")
    ]
    path = written(tmp_path, {"x": flat, "y": flat})
    t = comparison_tables(load_comparison_input(path, OPTS), OPTS)
    assert t.regions == [] and t.genes == []


def damage(path: Path, table: str, column: str, value: str) -> None:
    import csv

    drop_checksums(path.parent / "evidence")
    f = path.parent / "evidence" / table
    with f.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
        names = list(rows[0])
    for r in rows:
        r[column] = value
    with f.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=names)
        w.writeheader()
        w.writerows(rows)


def test_a_damaged_tumour_is_named_in_the_error(tmp_path: Path) -> None:
    path = written(tmp_path, {"p": None, "m": None})
    damage(tmp_path / "m" / "results.json", "segments.csv", "total_cn", "oops")
    inp = load_comparison_input(path, OPTS)
    with pytest.raises(FigureError) as e:
        comparison_tables(inp, OPTS)
    assert e.value.kind == "damaged" and str(e.value).startswith("m: ")


def test_a_damaged_genes_table_is_a_clean_error(tmp_path: Path) -> None:
    path = written(tmp_path, {"p": None, "m": no_amp()}, baseline="p")
    damage(tmp_path / "p" / "results.json", "genes.csv", "start", "oops")
    inp = load_comparison_input(path, OPTS)
    with pytest.raises(FigureError) as e:
        comparison_tables(inp, OPTS)
    assert e.value.kind == "damaged" and str(e.value).startswith("p: ")


def test_arm_differs_marks_only_the_changed_arm(tmp_path: Path) -> None:
    p17 = next(a for a in arms(GenomeBuild.GRCH38) if a.name == "17p")
    n = chromosome_length(GenomeBuild.GRCH38, "17")
    loss = [s for s in base_specs() if s[0] != "17"] + [
        ("17", 1, p17.end, 1.0, 1.0, 0.0),
        ("17", p17.end + 1, n, 2.0, 1.0, 1.0),
    ]
    path = written(tmp_path, {"p": None, "m": loss}, baseline="p")
    t = comparison_tables(load_comparison_input(path, OPTS), OPTS)
    flagged = {(r["label"], r["arm"]) for r in t.arms if r["differs"]}
    assert flagged == {("p", "17p"), ("m", "17p")}


def test_difference_tracks_follow_baseline_and_count(tmp_path: Path) -> None:
    three = {"a": None, "b": no_amp(), "c": None}
    with_base = comparison_tables(
        load_comparison_input(written(tmp_path / "x", three, baseline="a"), OPTS), OPTS
    )
    assert len(with_base.difference) == 2
    no_base = comparison_tables(load_comparison_input(written(tmp_path / "y", three), OPTS), OPTS)
    assert no_base.difference == {}
    two = comparison_tables(
        load_comparison_input(written(tmp_path / "z", {"a": None, "b": no_amp()}), OPTS), OPTS
    )
    assert len(two.difference) == 1


@pytest.mark.parametrize("mode", ["non_numeric", "nan", "truncated"])
def test_malformed_difference_table_is_a_comparison_error(tmp_path: Path, mode: str) -> None:
    path = written(tmp_path, {"p": None, "m": no_amp()}, baseline="p")
    f = path.parent / "tables" / "difference.tsv"
    lines = f.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    cells = lines[1].split("\t")
    i = header.index("difference")
    if mode == "truncated":
        lines[1] = "\t".join(cells[:1])
    else:
        cells[i] = "oops" if mode == "non_numeric" else "nan"
        lines[1] = "\t".join(cells)
    f.write_text("\n".join(lines) + "\n", encoding="utf-8")
    inp = load_comparison_input(path, OPTS)
    with pytest.raises(FigureError) as e:
        comparison_tables(inp, OPTS)
    assert e.value.kind == "comparison"


def test_three_tumours_whose_pairs_disagree_get_the_differs_by_pair_style(
    tmp_path: Path,
) -> None:
    # p's amplification is shared with m and only in p against n.
    path = written(tmp_path, {"p": None, "m": None, "n": no_amp()}, baseline="p")
    t = comparison_tables(load_comparison_input(path, OPTS), OPTS)
    p_amp = next(r for r in t.regions if r["label"] == "p" and r["type"] == "amplification")
    assert (p_amp["verdict"], p_amp["style"]) == ("differs_by_pair", "mixed")
    assert "p and m: shared" in p_amp["tooltip"] and "p and n: only in p" in p_amp["tooltip"]
    m_amp = next(r for r in t.regions if r["label"] == "m" and r["type"] == "amplification")
    assert (m_amp["verdict"], m_amp["style"]) == ("shared", "shared")
    p_del = next(r for r in t.regions if r["label"] == "p" and r["type"] == "deep_deletion")
    assert p_del["style"] == "shared"  # shared with both m and n
    ccnd1 = next(g for g in t.genes if g["label"] == "p" and g["symbol"] == "CCND1")
    assert ccnd1["verdict"] == "differs_by_pair"
    assert "p and m: shared" in ccnd1["tooltip"] and "p and n: only in p" in ccnd1["tooltip"]
    assert sum(g["label"] == "p" and g["symbol"] == "CCND1" for g in t.genes) == 1


def test_regions_with_no_verdict_made_are_neutral_never_partial(tmp_path: Path) -> None:
    from dataclasses import replace

    path = written(tmp_path, {"p": None, "m": None}, baseline="p")
    inp = load_comparison_input(path, OPTS)
    for verdict in ("not_assessed", "not_comparable"):
        pairs = [
            p.model_copy(
                update={
                    "comparisons": [
                        c.model_copy(update={"verdict": verdict, "confidence": None})
                        if c.kind == "region"
                        else c
                        for c in p.comparisons
                    ]
                }
            )
            for p in inp.file.pairs
        ]
        changed = replace(inp, file=inp.file.model_copy(update={"pairs": pairs}))
        t = comparison_tables(changed, OPTS)
        assert t.regions and {r["style"] for r in t.regions} == {"neutral"}, verdict
    no_verdicts = [p.model_copy(update={"comparisons": []}) for p in inp.file.pairs]
    t = comparison_tables(
        replace(inp, file=inp.file.model_copy(update={"pairs": no_verdicts})), OPTS
    )
    assert {(r["style"], r["tooltip"].endswith("not compared")) for r in t.regions} == {
        ("neutral", True)
    }


def test_a_tumour_whose_regions_failed_is_named_not_read_as_none(tmp_path: Path) -> None:
    from dataclasses import replace

    from onca.evidence.model import Finding

    path = written(tmp_path, {"p": None, "m": None}, baseline="p")
    inp = load_comparison_input(path, OPTS)
    label, fi = inp.tumours[1]
    findings = [f for f in fi.bundle.findings if f.tool != "gene_cn"] + [
        Finding(id="gene_cn", title="Genes", tool="gene_cn", status="failed", reason="it broke")
    ]
    tables = {**fi.bundle.tables, "regions": [], "genes": []}
    broken = replace(
        fi, bundle=fi.bundle.model_copy(update={"findings": findings, "tables": tables})
    )
    t = comparison_tables(replace(inp, tumours=(inp.tumours[0], (label, broken))), OPTS)
    assert t.regions_unassessed == {"m": "it broke"}
