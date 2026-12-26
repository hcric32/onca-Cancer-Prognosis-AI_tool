"""The PCAWG two-hit checks V1-V4, on made-up tumours only."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from scripts.validation import two_hit_checks as tcga
from scripts.validation import two_hit_checks_pcawg as m
from tests.test_two_hit_checks_script import mutation, tumour


def case(i: int, **kw: Any) -> dict[str, Any]:
    view = {
        **{"breaking": True, "state": "copy_lost", "answer": "likely", "counted": 1},
        **{"highs": [0.95], "total": 1.0, "in_loh": True, "alt": 24, "ref": 16},
        "segment": (1, 100),
    }
    view |= {k: kw.pop(k) for k in list(kw) if k in view}
    blank = view | {"breaking": False, "state": "no_copy_lost", "answer": "no_hit"}
    base = {
        **{"name": f"T{i:04d}", "type": "A", "purity": 0.6, "qc_fails": False},
        **{"others": [True, False], "tp53_other": False, "loh_elsewhere": (i % 7) / 10},
        **{"pairs": 196, "different": [], "with_mutation": 1, "with_mutation_different": 0},
        "views": {m.GENE: view, **{g: blank for g in m.OTHER_GENES}},
    }
    return base | kw


def test_v2_marks_and_who_is_left_out() -> None:
    good = [case(i) for i in range(65)]
    bad = [case(100 + i, answer="possible") for i in range(15)]
    out = [
        case(200, total=2.0),
        case(201, state="deleted"),
        case(202, qc_fails=True),
        case(203, highs=[]),
        case(204, in_loh=False),
        case(205, breaking=False),
    ]
    r = m.check_v2(good + bad + out)
    assert (r["status"], r["tumours"], r["likely"]) == (tcga.PASS, 80, 65)
    assert r["low"] == pytest.approx(0.713, abs=0.001) and sum(r["left_out"].values()) == 5
    assert m.check_v2([*good[:64], *bad, case(300, answer="possible")])["status"] == tcga.FAIL
    assert m.check_v2(good[:59])["status"] == tcga.NO_DATA


def test_v3_needs_a_link_beyond_general_loh() -> None:
    clean = {"breaking": False}
    linked = [case(i, state="copy_lost" if i % 5 else "no_copy_lost") for i in range(150)]
    kept = [
        case(500 + i, **clean, state="no_copy_lost" if i % 5 else "copy_lost") for i in range(150)
    ]
    same = [case(500 + i, **clean, state=c["views"][m.GENE]["state"]) for i, c in enumerate(linked)]
    r = m.check_v3(linked + kept)
    assert r["status"] == tcga.PASS and r["mutated_in_informative_strata"] == 150
    assert m.check_v3(linked + same)["status"] == tcga.FAIL
    assert m.check_v3(linked[:90] + kept)["status"] == tcga.NO_DATA
    # Another TP53 change keeps a tumour out of the comparison group.
    dirty = [c | {"tp53_other": True} for c in kept]
    assert m.check_v3(linked + dirty)["status"] == tcga.NO_DATA
    # General instability alone: LOH and mutation go together only through LOH elsewhere.
    mixed = [
        case(i, breaking=i % 10 < (8 if high else 2), loh_elsewhere=0.9 if high else 0.1,
             state="copy_lost" if (i // 10) % 10 < (8 if high else 2) else "no_copy_lost")
        for high in (0, 1, 1)
        for i in range(high * 1000, high * 1000 + 200)
    ]  # fmt: skip
    assert m.check_v3([c | {"name": f"M{i:04d}"} for i, c in enumerate(mixed)])["status"] == (
        tcga.FAIL
    )


def test_v4_fails_when_the_test_tells_nothing_apart() -> None:
    assert m.check_v4([case(i) for i in range(50)])["status"] == tcga.PASS
    always = m.check_v4([case(i, others=[True, True]) for i in range(50)])
    assert always["status"] == tcga.FAIL and always["difference"] == 0
    r = m.check_v4([*(case(i) for i in range(39)), *(case(90 + i, others=[]) for i in range(9))])
    assert r["status"] == tcga.NO_DATA and r["tumours"] == 39


def test_v1_reports_each_difference() -> None:
    cases = [case(i) for i in range(20)]
    assert m.check_v1(cases)["status"] == tcga.PASS
    one = [cases[0] | {"different": [("TP53", "likely", "possible")]}, *cases[1:]]
    assert m.check_v1(one)["status"] == tcga.TO_EXPLAIN
    many = [cases[0] | {"different": [("TP53", "likely", "possible")] * 9}, *cases[1:]]
    assert m.check_v1(many)["status"] == tcga.FAIL


def test_a_mutation_on_one_of_two_copies_often_passes() -> None:
    assert m.chance_one_copy_passes(43, 0.6, 2.0) == pytest.approx(0.54, abs=0.01)
    assert m.chance_one_copy_passes(1000, 0.6, 2.0) < 0.001


def test_judge_reads_the_tp53_segment_and_the_other_snvs() -> None:
    gene = tcga.PANEL[tcga.INDEX["TP53"]]
    job = tumour([mutation("TP53", "Nonsense_Mutation")])
    snvs = [m.Snv(1000, 60, 40), m.Snv(2000, 2, 98), m.Snv(gene.start + 5, 60, 40)]
    found = m.judge(m.Case(job, snvs))
    assert not isinstance(found, str)
    view = found["views"]["TP53"]
    assert (view["answer"], view["total"], view["in_loh"]) == ("likely", 1.0, True)
    assert (view["alt"], view["ref"]) == (80, 20)
    assert found["others"] == [True, False]  # the one inside TP53 is not used
    assert found["different"] == [] and found["pairs"] == 196 and found["tp53_other"]
    kept, out = m.one_copy_group([found | {"name": "T", "type": "A"}])
    assert len(kept) == 1 and out == {}


def test_judge_on_a_gene_without_loss_or_mutation() -> None:
    found = m.judge(m.Case(tumour([mutation("RB1", "Silent")], lost="none"), []))
    assert not isinstance(found, str)
    assert not found["views"]["TP53"]["breaking"] and not found["tp53_other"]
    assert found["loh_elsewhere"] == 0 and found["others"] == []


def test_read_maf_renames_positions_and_counts_every_row() -> None:
    names = ["Hugo_Symbol", "Chromosome", "Start_position", "End_position"]
    names += ["Variant_Classification", "Variant_Type", "Reference_Allele", "Tumor_Seq_Allele2"]
    names += ["Tumor_Sample_Barcode", "t_alt_count", "t_ref_count"]
    rows = [
        ["TP53", "17", "7577000", "7577000", "Nonsense_Mutation", "SNP", "G", "A", "a", "9", "11"],
        ["ZZZ9", "17", "100", "100", "IGR", "SNP", "G", "A", "a", "3", "7"],
        ["ZZZ9", "17", "200", "200", "IGR", "DEL", "G", "-", "a", "3", "7"],
        ["ZZZ9", "1", "300", "300", "IGR", "SNP", "G", "A", "a", "3", "7"],
        ["TP53", "17", "7577000", "7577000", "Nonsense_Mutation", "SNP", "G", "A", "b", "9", "11"],
    ]
    lines = ["\t".join(r) + "\n" for r in [names, *rows]]
    columns, kept, snvs, count = m.read_maf(lines, {"a"})
    assert "Start_Position" in columns and "Start_position" not in columns
    assert kept["a"][0][columns.index("Hugo_Symbol")] == "TP53" and set(kept) == {"a"}
    assert snvs == {"a": [m.Snv(7577000, 9, 11), m.Snv(100, 3, 7)]} and count == {"a": 4}


def test_read_maf_keeps_a_readable_row_and_few_nameless_ones() -> None:
    gene = tcga.PANEL[tcga.INDEX["TP53"]]
    names = ["Hugo_Symbol", "Chromosome", "Start_position", "End_position"]
    names += ["Variant_Classification", "Variant_Type", "Reference_Allele", "Tumor_Seq_Allele2"]
    names += ["Tumor_Sample_Barcode", "t_alt_count", "t_ref_count"]

    def row(symbol: str, at: int, effect: str) -> str:
        return "\t".join([symbol, "17", *[str(at)] * 2, effect, "SNP", "G", "A", "a", "9", "9"])

    rows = [
        row("Unknown", 100, "IGR"),
        row("Unknown", gene.start + 1, "IGR"),
        row("ZZZ9", 200, "Intron"),
        row("ZZZ9", 300, "Intron"),
    ]
    _, kept, _, count = m.read_maf(["\t".join(names), *rows], {"a"})
    assert [r[0] for r in kept["a"]] == ["Unknown", "ZZZ9"] and count["a"] == 4


def test_other_genes_are_judged_by_their_own_answer() -> None:
    c = case(0)
    c["views"]["VHL"] = c["views"][m.GENE] | {"answer": "likely"}
    c["views"][m.GENE] = c["views"][m.GENE] | {"breaking": False, "answer": "one_hit"}
    vhl = m.without_a_mark([c])["other_genes"]["VHL"]
    assert (vhl["tumours"], vhl["likely"]) == (1, 1)


def test_h2_figure_does_not_count_a_partly_deleted_gene_as_likely() -> None:
    r = m.h2_figure([case(0), case(1, state="partly_deleted"), case(2, state="unknown")])
    assert (r["tumours"], r["likely"], r["ceiling_with_loh"]) == (2, 1, 0.5)


def test_segments_become_the_shared_form(tmp_path: Path) -> None:
    file = tmp_path / "s.txt"
    columns = ["sample", "chr", "startpos", "endpos", "nMajor", "nMinor"]
    pd.DataFrame([("a", "17", 1, 9, 2, 0)], columns=columns).to_csv(file, sep="\t", index=False)
    assert m.segments_of(file).iloc[0].tolist() == ["17", 1, 9, 2.0, 2.0, 0.0]


def test_summary_text_and_unmarked_results() -> None:
    cases = [case(i, total=1.0 + i % 3) for i in range(240)]
    checks = {
        "V1": m.check_v1(cases),
        "V2": m.check_v2(cases),
        "V3": m.check_v3(cases),
        "V4": m.check_v4(cases),
    }
    extra = m.without_a_mark(cases)
    assert extra["two_copies_left"]["tumours"] == extra["three_or_more_copies_left"]["tumours"]
    assert (
        extra["h2_figure"]["ceiling_with_loh"] == 1 and extra["other_genes"]["RB1"]["tumours"] == 0
    )
    assert math.isnan(extra["other_genes"]["RB1"]["share"])
    text = m.markdown(
        {
            **{"date": "x", "approved_definitions": "a" * 9, "head": "b" * 9, "tumours": 240},
            **{"left_out": {"grey-listed": 1}, "refused": {}, "checks": checks, "all_pass": False},
            "without_a_mark": extra,
        }
    )
    assert "All four pass: no." in text and "T00" not in text


def test_refuses_without_an_approved_commit() -> None:
    with pytest.raises(SystemExit, match="Refused"):
        m.main(["--approved-definitions", "0" * 40])
