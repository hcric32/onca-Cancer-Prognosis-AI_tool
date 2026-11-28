"""Tests for the evolution-path build script (synthetic raw folder, no real data)."""

import json
from pathlib import Path

import pandas as pd

from onca.annotation import arms
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from scripts.validation import build_evolution_paths

HEADER = "sample\tchr\tstartpos\tendpos\tnMajor\tnMinor"
N_AAA = 40
N_BBB = 5


def _segments(name: str) -> str:
    p17 = next(a for a in arms(GenomeBuild.GRCH37) if a.name == "17p")
    rows = []
    for c in AUTOSOMES:
        end = chromosome_length(GenomeBuild.GRCH37, c)
        if c == "17":
            rows.append(f"{name}\t17\t1\t{p17.end}\t2\t0")
            rows.append(f"{name}\t17\t{p17.end + 1}\t{end}\t2\t2")
        else:
            rows.append(f"{name}\t{c}\t1\t{end}\t2\t2")
    return HEADER + "\n" + "\n".join(rows) + "\n"


def _raw_dir(tmp_path: Path) -> Path:
    raw = tmp_path / "raw"
    (raw / "segments").mkdir(parents=True)
    lines = ["name\tcancer_type\tpurity\tploidy\tWGD\tQC"]
    names = [f"a{i}" for i in range(N_AAA)] + [f"b{i}" for i in range(N_BBB)]
    for n in names:
        lines.append(f"{n}\t{'AAA' if n[0] == 'a' else 'BBB'}\t0.8\t4.0\t1\tPass")
    (raw / "summary.tsv").write_text("\n".join(lines) + "\n")
    for n in names:
        (raw / "segments" / f"{n}.segments.txt").write_text(_segments(n))
    return raw


def test_aaa_gets_before_tier_loss_and_bbb_no_path(tmp_path: Path) -> None:
    paths, df = build_evolution_paths.build_paths(_raw_dir(tmp_path))
    assert len(df) == N_AAA + N_BBB
    assert "BBB" not in paths.paths
    aaa = paths.paths["AAA"]
    assert (aaa.n_total, aaa.n_doubled) == (N_AAA, N_AAA)
    ev = {e.event_id: e for e in aaa.events}
    assert ev["17p_loss"].tier == "before"
    assert ev["17p_loss"].fraction_in_tier > 0.99
    assert ev["17p_loss"].prevalence == 1.0
    assert len(ev) == len(aaa.events)
    assert paths.approval_commit == "7bd4ee3"


def test_main_writes_tsv_and_json(tmp_path: Path) -> None:
    out = tmp_path / "out"
    j = tmp_path / "paths.json"
    rc = build_evolution_paths.main(
        ["--raw", str(_raw_dir(tmp_path)), "--out-dir", str(out), "--paths-out", str(j)]
    )
    assert rc == 0
    tsv = pd.read_csv(out / "evolution_labels.tsv", sep="\t")
    assert len(tsv) == N_AAA + N_BBB
    assert {"case", "cancer_type", "wgd", "qc_verdict"} <= set(tsv.columns)
    data = json.loads(j.read_text())
    assert "AAA" in data["paths"]
    assert data["built_from"].startswith("ASCAT TCGA hg19 release (raw summary.tsv sha256 ")


def test_wilson_interval_contains_the_observed_fraction_at_the_edges() -> None:
    for n in (1, 5, 40, 500, 4517):
        for k in (0, n):
            lo, hi = build_evolution_paths.wilson(k, n)
            assert 0.0 <= lo <= k / n <= hi <= 1.0
    lo, hi = build_evolution_paths.wilson(30, 40)
    assert lo < 0.75 < hi
