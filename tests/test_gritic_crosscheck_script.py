"""Tests for the GRITIC cross-check of check 1w (synthetic route tables, no real data)."""

import io
import json
import zipfile
from pathlib import Path

import pandas as pd

from onca.annotation import arms
from onca.evolution.registry import load_evolution_registry
from onca.genome import GenomeBuild, chromosome_length
from scripts.validation import gritic_crosscheck as m

B = GenomeBuild.GRCH37
NAN = float("nan")


def _arm(name: str):  # type: ignore[no-untyped-def]
    return next(a for a in arms(B) if a.name == name)


def _node(
    case: str, arm: str, route: str, prob: float, timing: float, wgd: float = 0.6,
    major: int = 3, minor: int = 1, seg: str | None = None,
) -> dict:  # fmt: skip
    a = _arm(arm)
    return dict(
        case=case, Segment_ID=seg or f"{a.chromosome}-{a.start}-{a.end}", Chromosome=a.chromosome,
        Segment_Start=a.start, Segment_End=a.end, Major_CN=major, Minor_CN=minor, Route=route,
        Probability=prob, Timing=timing, WGD_Timing=wgd,
    )  # fmt: skip


def _calls(nodes: list[dict]) -> pd.DataFrame:
    routes = m.reduce_routes(pd.DataFrame(nodes))
    return m.arm_calls(routes, list(arms(B)), load_evolution_registry(), 0.8)


def test_arm_calls_posterior_weighting() -> None:
    clear = _calls([_node("c1", "1p", "A", 0.85, 0.3), _node("c1", "1p", "B", 0.15, 0.8)])
    assert list(clear.columns) == ["case", "arm", "p_before", "gritic_label"]
    row = clear.iloc[0]
    assert (row["case"], row["arm"], row["gritic_label"]) == ("c1", "1p", "before")
    assert abs(row["p_before"] - 0.85) < 1e-9
    split = _calls([_node("c1", "1p", "A", 0.6, 0.3), _node("c1", "1p", "B", 0.4, 0.8)])
    assert split.iloc[0]["gritic_label"] == "ambiguous"
    # probabilities are normalised per segment; mostly-after routes give "after"
    unnorm = _calls([_node("c1", "1p", "A", 0.01, 0.3), _node("c1", "1p", "B", 0.09, 0.8)])
    assert unnorm.iloc[0]["gritic_label"] == "after"
    assert abs(unnorm.iloc[0]["p_before"] - 0.1) < 1e-9


def test_route_with_gains_on_both_sides_of_wgd() -> None:
    # one route, two gain nodes on either side of the WGD: GRITIC's own rule (any gain node
    # before the WGD, pre_post_non_gain.py / arm_pre_post.py) classes it before
    two = [_node("c1", "1p", "A", 1.0, 0.3), _node("c1", "1p", "A", 1.0, 0.8)]
    assert _calls(two).iloc[0]["gritic_label"] == "before"
    # the sensitivity rule (all gain nodes before the WGD) classes the same route after
    routes = m.reduce_routes(pd.DataFrame(two))
    alls = m.arm_calls(routes, list(arms(B)), load_evolution_registry(), 0.8, flag="all_before")
    assert alls.iloc[0]["gritic_label"] == "after"
    # a gain timed exactly at the WGD is not before it
    tie = _calls([_node("c1", "1p", "A", 1.0, 0.6)])
    assert tie.iloc[0]["gritic_label"] == "after"


def test_arm_calls_dominant_state_and_no_wgd() -> None:
    a = _arm("2q")
    mid = (a.start + a.end) // 2
    half = [
        dict(_node("c1", "2q", "A", 1.0, 0.3), Segment_ID="s1", Segment_End=mid),
        dict(_node("c1", "2q", "A", 1.0, 0.3, major=4, minor=2), Segment_ID="s2",
             Segment_Start=mid + 1),
    ]  # fmt: skip
    assert _calls(half).empty  # mixed state: no call
    assert _calls([_node("c2", "1p", "A", 1.0, 0.3, wgd=NAN)]).empty  # GRITIC calls no WGD


def test_reduce_routes_across_chunks() -> None:
    nodes = pd.DataFrame([_node("c1", "1p", "A", 0.5, 0.3), _node("c1", "1p", "A", 0.5, 0.9)])
    parts = pd.concat([m.reduce_routes(nodes.iloc[:1]), m.reduce_routes(nodes.iloc[1:])])
    merged = m.merge_route_parts(parts)
    assert len(merged) == 1
    assert merged.iloc[0]["any_before"] and not merged.iloc[0]["all_before"]


def test_infer_build() -> None:
    g37 = {"1": 249_251_000, "9": 141_213_000}
    assert m.infer_build(g37) == "GRCh37"
    # chr20 is longer on GRCh38 than on GRCh37; chr1 fits both
    g38 = {"1": 248_956_000, "20": chromosome_length(GenomeBuild.GRCH38, "20")}
    assert m.infer_build(g38) == "GRCh38"
    assert m.infer_build({"1": 100_000_000}) == "unknown"  # fits both builds
    assert m.infer_build({}) == "unknown"


def _events() -> pd.DataFrame:
    return pd.DataFrame(
        [
            dict(case="u1", cancer_type="X", arm="1p", kind="gain", onca_label="before",
                 timing_label="before", excluded=""),
            dict(case="u1", cancer_type="X", arm="2p", kind="gain", onca_label="after",
                 timing_label="after", excluded=""),
            dict(case="u1", cancer_type="X", arm="3p", kind="loss", onca_label="after",
                 timing_label=NAN, excluded="loss_not_timed"),
        ]
    )  # fmt: skip


def test_not_run_when_build_not_grch37_or_no_join() -> None:
    calls = pd.DataFrame(
        [dict(case="u1", arm="1p", p_before=0.9, gritic_label="before"),
         dict(case="u1", arm="2p", p_before=0.1, gritic_label="after")]
    )  # fmt: skip
    wrong = m.summarise(_events(), calls, n_joined=1, build="GRCh38")
    assert wrong["not_run"] and "GRCh38" in wrong["not_run"]
    assert wrong["onca_vs_gritic"] is None and wrong["mutationtimer_vs_gritic"] is None
    none = m.summarise(_events(), calls.iloc[0:0], n_joined=0, build="GRCh37")
    assert none["not_run"] and "join" in none["not_run"]
    ok = m.summarise(_events(), calls, n_joined=1, build="GRCh37")
    assert ok["not_run"] is None and ok["n_joined"] == 1 and ok["build"] == "GRCh37"
    assert ok["onca_vs_gritic"]["n_events"] == 2
    assert ok["onca_vs_gritic"]["agreement"] == 1.0
    assert ok["mutationtimer_vs_gritic"]["n_events"] == 2


def _zip(path: Path, rows: list[dict]) -> Path:
    cols = [
        "Segment_ID", "Chromosome", "Segment_Start", "Segment_End", "Major_CN", "Minor_CN",
        "N_Mutations", "Route", "Probability", "Node", "Timing", "WGD_Status", "WGD_Timing",
        "Sample_ID",
    ]  # fmt: skip
    buf = io.StringIO()
    pd.DataFrame(rows)[cols].to_csv(buf, sep="\t", index=False)
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("PCAWG/complete_route_table_PCAWG.tsv", buf.getvalue())
    return path


def test_main_end_to_end(tmp_path: Path) -> None:
    a = _arm("1p")
    base = dict(
        Segment_ID=f"1-{a.start}-{a.end}", Chromosome="1", Segment_Start=a.start,
        Segment_End=249_251_000, Major_CN=3, Minor_CN=1, N_Mutations=50, Node=0,
        WGD_Status=True, WGD_Timing=0.6,
    )  # fmt: skip
    rows = [
        dict(base, Route="r1", Probability=0.9, Timing=0.3, Sample_ID="SA1"),
        dict(base, Route="r2", Probability=0.1, Timing=0.8, Sample_ID="SA1"),
        dict(base, Route="r1", Probability=1.0, Timing=0.3, Sample_ID="SA_other"),
    ]
    zpath = _zip(tmp_path / "g.zip", rows)
    timing = tmp_path / "t.txt"
    pd.DataFrame([dict(uuid="u1", icgc_sample_id="SA1")]).to_csv(timing, sep="\t", index=False)
    ev = tmp_path / "events.tsv"
    _events().to_csv(ev, sep="\t", index=False)
    out = tmp_path / "out.json"
    argv = ["--zip", str(zpath), "--timing-table", str(timing), "--events", str(ev),
            "--out", str(out), "--chunksize", "1"]  # fmt: skip
    assert m.main(argv) == 0
    s = json.loads(out.read_text())
    assert s["not_run"] is None and s["build"] == "GRCh37" and s["n_joined"] == 1
    assert s["onca_vs_gritic"]["n_events"] == 1  # 1p only; 2p has no GRITIC call
    missing = m.main([*argv[:4], "--events", str(tmp_path / "nope.tsv"), "--out", str(out)])
    assert missing == 0 and "missing input" in json.loads(out.read_text())["not_run"]
