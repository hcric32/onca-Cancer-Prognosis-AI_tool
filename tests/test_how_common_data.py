"""The packaged counts of arm changes in TCGA tumours without genome doubling."""

from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path

import pandas as pd
import pytest

from onca.how_common import MIN_TUMOURS, load_not_doubled_arms
from scripts.validation import build_how_common as bhc

SMALL = {"ACC": 14, "CHOL": 23, "DLBC": 29, "KICH": 29, "TGCT": 10, "UCS": 13}


def _rows() -> pd.DataFrame:
    # case, doubled, share of the genome with 2+ major copies, quality, ploidy, 1p, 1q
    rows = [
        ("a", False, 0.10, "passes", 2.1, 1, 0),
        ("b", False, 0.20, "passes_with_warnings", 1.9, -1, 0),
        ("c", False, 0.30, "passes", 2.0, None, 0),
        ("d", False, 0.40, "passes", 2.4, 0, 0),
        ("doubled", True, 0.90, "passes", 3.4, 1, 1),
        ("borderline", False, 0.47, "passes", 2.2, 1, 1),
        ("bad input", False, 0.10, "fails", 2.0, 1, 1),
        ("ploidy near 3", False, 0.10, "passes", 2.6, 1, 1),
    ]
    names = ["case", "wgd", bhc.FRACTION, "qc_verdict", bhc.PLOIDY, "arm.1p", "arm.1q"]
    return pd.DataFrame(rows, columns=names).assign(cancer_type="LIHC")


def test_only_tumours_that_would_get_the_table_are_compared_with() -> None:
    assert list(bhc.matched_group(_rows())["case"]) == ["a", "b", "c", "d"]


def test_counts_match_a_count_by_hand() -> None:
    t = bhc.count(bhc.matched_group(_rows()))["LIHC"]
    assert (t.n, t.no_change) == (4, 1)  # only d: no arm of c is known to be unchanged on 1p
    assert t.arms["1p"].model_dump() == {"gain": 1, "loss": 1, "n": 3}
    assert t.arms["1q"].model_dump() == {"gain": 0, "loss": 0, "n": 4}


def test_a_case_without_a_doubling_fraction_stops_the_build() -> None:
    rows = _rows()
    rows.loc[0, bhc.FRACTION] = float("nan")
    with pytest.raises(ValueError, match="no doubling fraction or ploidy"):
        bhc.matched_group(rows)


def test_packaged_counts() -> None:
    d = load_not_doubled_arms()
    lihc, brca = d.types["LIHC"], d.types["BRCA"]
    assert (lihc.n, lihc.no_change) == (198, 5)
    assert (lihc.arms["1q"].gain, lihc.arms["8q"].gain) == (133, 102)
    assert (lihc.arms["16q"].loss, lihc.arms["17p"].loss) == (59, 93)
    assert (brca.arms["17p"].loss, brca.arms["17p"].n) == (224, 468)
    assert sum(t.n for t in d.types.values()) == 5369
    assert {k: t.n for k, t in d.types.items() if t.n < MIN_TUMOURS} == SMALL
    assert len(d.types) == 33
    assert 0 < d.absolute_doubled < d.absolute_known <= 5369


def _arms() -> dict[str, tuple[str, int, int]]:
    text = (Path(bhc.__file__).parents[2] / "src/onca/data/arms_GRCh37.tsv").read_text()
    lines = [x for x in text.splitlines() if not x.startswith("#")]
    return {
        r["chromosome"] + r["arm"]: (r["chromosome"], int(r["start"]), int(r["end"]))
        for r in csv.DictReader(lines, delimiter="\t")
    }


@pytest.mark.reference
def test_a_separate_recount_from_segments_and_rows_agrees() -> None:
    """No code from onca.tools and no pandas: arm averages from the segment files, then totals."""
    from onca.config import data_dir

    raw = data_dir() / "reference/raw/ascat_tcga_hg19/segments"
    with (data_dir() / "validation/type_panel_rows.tsv").open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    arms, checked = _arms(), 0
    types = sorted({r["cancer_type"] for r in rows})
    assert len(types) == 33
    for ctype in types:
        some = 20 if ctype in bhc.CHECKED else 3
        plain = [r for r in rows if r["cancer_type"] == ctype and r["wgd"] == "False"][:some]
        for r in plain:
            total: dict[str, float] = defaultdict(float)
            length: dict[str, int] = defaultdict(int)
            with (raw / f"{r['case']}.segments.txt").open() as fh:
                for s in csv.DictReader(fh, delimiter="\t"):
                    chrom = s["chr"].removeprefix("chr")
                    for name, (c, start, end) in arms.items():
                        both = min(int(s["endpos"]), end) - max(int(s["startpos"]), start) + 1
                        if c == chrom and both > 0:
                            total[name] += both * (int(s["nMajor"]) + int(s["nMinor"]))
                            length[name] += both
            for key in (k for k in r if k.startswith("arm.") and r[k] != ""):
                name = key.removeprefix("arm.")
                mean = total[name] / length[name]
                state = 1 if mean >= 2.5 else -1 if mean <= 1.5 else 0
                near = any(math.isclose(mean, cut, abs_tol=1e-6) for cut in (1.5, 2.5))
                assert near or state == int(float(r[key])), (r["case"], name, mean)
                checked += 1
    assert checked > 4000
    values = bhc.doubling_values()
    fractions, ploidies = values[bhc.FRACTION].to_dict(), values[bhc.PLOIDY].to_dict()
    with (data_dir() / "validation/absolute_recount.tsv").open() as fh:
        absolute: dict[str, str] = {}
        for a in csv.DictReader(fh, delimiter="\t"):
            absolute.setdefault(a["patient"], a["genome_doublings"])
    got: dict[tuple[str, str], int] = defaultdict(int)
    known = doubled = 0
    for r in rows:
        if r["wgd"] != "False" or r["qc_verdict"] == "fails":
            continue
        if 0.45 <= fractions[r["case"]] <= 0.55 or not 1.5 <= ploidies[r["case"]] <= 2.5:
            continue
        ctype = r["cancer_type"]
        states = {k[4:]: int(float(r[k])) for k in r if k.startswith("arm.") and r[k] != ""}
        got[ctype, "n"] += 1
        got[ctype, "no change"] += not any(states.values())
        for name, state in states.items():
            got[ctype, f"{name} {state}"] += 1
        if absolute.get(r["case"][:12]):
            known += 1
            doubled += float(absolute[r["case"][:12]]) >= 1
    data = load_not_doubled_arms()
    assert (known, doubled) == (data.absolute_known, data.absolute_doubled)
    for ctype, t in data.types.items():
        assert (got[ctype, "n"], got[ctype, "no change"]) == (t.n, t.no_change), ctype
        for name, c in t.arms.items():
            here = [got[ctype, f"{name} {state}"] for state in (1, -1, 0)]
            assert (here[0], here[1], sum(here)) == (c.gain, c.loss, c.n), (ctype, name)
