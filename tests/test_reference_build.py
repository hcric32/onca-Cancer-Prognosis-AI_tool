import logging
from collections.abc import Sequence
from pathlib import Path

import pandas as pd
import pytest

from onca.errors import InputError
from onca.genome import GenomeBuild, chromosome_length
from onca.models import TumourProfile
from onca.reference.build import build_reference
from onca.reference.store import ReferenceStore
from onca.tools.cin_signatures import BatchResult


class FakeBackend:
    name = "fake"
    citation = "-"
    licence_notice = "-"
    unavailable_reason = "-"

    def available(self) -> bool:
        return True

    def quantify_many(self, profiles: Sequence[TumourProfile]) -> BatchResult:
        return BatchResult(
            package_version="0",
            activities={
                p.sample_label: {"CX1": 0.7, "CX2": 0.3, "CX7": 0.0, "CX14": 0.0} for p in profiles
            },
            excluded=[],
        )


class ExcludingBackend:
    """Excludes the first profile in the batch, as a real backend would for a quiet sample."""

    name = "excluding"
    citation = "-"
    licence_notice = "-"
    unavailable_reason = "-"

    def available(self) -> bool:
        return True

    def quantify_many(self, profiles: Sequence[TumourProfile]) -> BatchResult:
        excluded = [profiles[0].sample_label] if profiles else []
        return BatchResult(
            package_version="0",
            activities={p.sample_label: {"CX1": 0.7} for p in profiles[1:]},
            excluded=excluded,
        )


class SilentlyDroppingBackend:
    """Buggy backend: drops a profile from activities without listing it as excluded."""

    name = "silent"
    citation = "-"
    licence_notice = "-"
    unavailable_reason = "-"

    def available(self) -> bool:
        return True

    def quantify_many(self, profiles: Sequence[TumourProfile]) -> BatchResult:
        return BatchResult(
            package_version="0",
            activities={p.sample_label: {"CX1": 0.7} for p in profiles[1:]},
            excluded=[],
        )


def write_raw(root: Path) -> None:
    (root / "segments").mkdir(parents=True)
    pd.DataFrame(
        {
            "name": ["TCGA-A", "TCGA-B"],
            "cancer_type": ["BRCA", "OV"],
            "purity": [0.5, 0.7],
            "ploidy": [2.0, 4.0],
            "WGD": [0, 1],
            "QC": ["Pass", "Pass"],
            "LOH": [0.05, 0.12],
            "homdel_fraction": [0.0, 0.01],
            "GI": [0.2, 0.4],
        }
    ).to_csv(root / "summary.tsv", sep="\t", index=False)
    for name, (ma, mi) in {"TCGA-A": (1, 1), "TCGA-B": (2, 2)}.items():
        lines = ["sample\tchr\tstartpos\tendpos\tnMajor\tnMinor"]
        lines += [
            f"{name}\t{c}\t1\t{chromosome_length(GenomeBuild.GRCH37, str(c))}\t{ma}\t{mi}"
            for c in range(1, 23)
        ]
        (root / "segments" / f"{name}.segments.txt").write_text("\n".join(lines) + "\n")


def write_raw_two_cin_eligible(root: Path) -> None:
    """Two cases that both clear MIN_CN_EVENTS, so a batch CIN backend sees both."""
    (root / "segments").mkdir(parents=True)
    pd.DataFrame(
        {
            "name": ["TCGA-X", "TCGA-Y"],
            "cancer_type": ["BRCA", "OV"],
            "purity": [0.5, 0.7],
            "ploidy": [3.0, 4.0],
            "WGD": [0, 1],
            "QC": ["Pass", "Pass"],
        }
    ).to_csv(root / "summary.tsv", sep="\t", index=False)
    for name, (ma, mi) in {"TCGA-X": (2, 1), "TCGA-Y": (2, 2)}.items():
        lines = ["sample\tchr\tstartpos\tendpos\tnMajor\tnMinor"]
        lines += [f"{name}\t{c}\t1\t40000000\t{ma}\t{mi}" for c in range(1, 23)]
        (root / "segments" / f"{name}.segments.txt").write_text("\n".join(lines) + "\n")


def test_build_writes_values_and_manifest(tmp_path: Path) -> None:
    raw, out = tmp_path / "raw", tmp_path / "ref"
    write_raw(raw)
    manifest = build_reference(raw, out, FakeBackend())
    assert manifest.n_cases == 2
    assert manifest.qc_filter == "Pass"
    assert manifest.n_dropped_qc == 0
    store = ReferenceStore.load(out, all_features=True)
    assert store.manifest == manifest
    features = set(store.values["feature"])
    expected = {
        "ploidy.ploidy",
        "wgd.fraction_major_cn_ge_2",
        "ascat.wgd",
        "ascat.ploidy",
        "ascat.LOH",
        "ascat.homdel_fraction",
        "ascat.GI",
        "cin_signatures.CX1",
        "aneuploidy.score",
        "aneuploidy.arm_call.1p",
        "wgii.wgii",
        "loh.loh_fraction",
        "loh.homdel_fraction",
    }
    assert expected <= features
    # ASCAT reference copy number is whole-number: CX7/CX14 are withheld, as for user input.
    assert not features & {"cin_signatures.CX7", "cin_signatures.CX14"}
    assert any(f.startswith("gene_cn.state.") for f in features)
    is_b = store.values.case == "TCGA-B"
    is_wgd_frac = store.values.feature == "wgd.fraction_major_cn_ge_2"
    b = store.values[is_b & is_wgd_frac]
    assert float(b.value.iloc[0]) == 1.0


def test_missing_segments_file_logs_warning_and_is_skipped(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    raw, out = tmp_path / "raw", tmp_path / "ref"
    write_raw(raw)
    summary_path = raw / "summary.tsv"
    df = pd.read_csv(summary_path, sep="\t")
    missing_row = pd.DataFrame(
        [
            {
                "name": "TCGA-C",
                "cancer_type": "LUAD",
                "purity": 0.6,
                "ploidy": 2.0,
                "WGD": 0,
                "QC": "Pass",
            }
        ]
    )
    pd.concat([df, missing_row], ignore_index=True).to_csv(summary_path, sep="\t", index=False)

    with caplog.at_level(logging.WARNING):
        manifest = build_reference(raw, out, FakeBackend())

    assert manifest.n_cases == 2  # TCGA-C skipped, TCGA-A and TCGA-B unaffected
    warnings = [r.message for r in caplog.records if r.levelno == logging.WARNING]
    assert any("TCGA-C" in m and "no segments file" in m for m in warnings)
    store = ReferenceStore.load(out)
    assert "TCGA-C" not in set(store.values["case"])
    assert {"TCGA-A", "TCGA-B"} <= set(store.values["case"])


def test_cin_exclusion_is_logged_and_other_case_unaffected(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    raw, out = tmp_path / "raw", tmp_path / "ref"
    write_raw_two_cin_eligible(raw)

    with caplog.at_level(logging.WARNING):
        build_reference(raw, out, ExcludingBackend())

    warnings = [r.message for r in caplog.records if r.levelno == logging.WARNING]
    assert any("TCGA-X" in m and "excluded" in m for m in warnings)
    store = ReferenceStore.load(out)
    cin_cases = set(store.values[store.values["feature"] == "cin_signatures.CX1"]["case"])
    assert cin_cases == {"TCGA-Y"}
    # Non-CIN features for the excluded case are unaffected by the exclusion.
    assert "TCGA-X" in set(store.values[store.values["feature"] == "ploidy.ploidy"]["case"])


def test_backend_dropping_case_without_marking_excluded_is_logged(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    raw, out = tmp_path / "raw", tmp_path / "ref"
    write_raw_two_cin_eligible(raw)

    with caplog.at_level(logging.WARNING):
        build_reference(raw, out, SilentlyDroppingBackend())

    warnings = [r.message for r in caplog.records if r.levelno == logging.WARNING]
    assert any("TCGA-X" in m and "not marked excluded" in m for m in warnings)


def test_only_qc_pass_cases_enter_the_reference(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    raw, out = tmp_path / "raw", tmp_path / "ref"
    write_raw(raw)
    summary_path = raw / "summary.tsv"
    df = pd.read_csv(summary_path, sep="\t")
    df.loc[df["name"] == "TCGA-B", "QC"] = "Likely normal"
    df.to_csv(summary_path, sep="\t", index=False)

    with caplog.at_level(logging.INFO):
        manifest = build_reference(raw, out, FakeBackend())

    assert manifest.qc_filter == "Pass"
    assert manifest.n_dropped_qc == 1
    assert manifest.n_cases == 1
    assert set(ReferenceStore.load(out).values["case"]) == {"TCGA-A"}
    assert any("1" in r.getMessage() and "QC" in r.getMessage() for r in caplog.records)


def test_summary_without_qc_column_is_rejected(tmp_path: Path) -> None:
    raw, out = tmp_path / "raw", tmp_path / "ref"
    write_raw(raw)
    summary_path = raw / "summary.tsv"
    pd.read_csv(summary_path, sep="\t").drop(columns="QC").to_csv(
        summary_path, sep="\t", index=False
    )
    with pytest.raises(InputError, match="QC"):
        build_reference(raw, out, FakeBackend())


def test_build_writes_region_features(tmp_path: Path) -> None:
    raw, out = tmp_path / "raw", tmp_path / "ref"
    write_raw(raw)
    length = chromosome_length(GenomeBuild.GRCH37, "7")
    amp = f"TCGA-A\t7\t1\t{length}\t20\t0"
    seg = raw / "segments" / "TCGA-A.segments.txt"
    kept = [ln for ln in seg.read_text().splitlines() if ln.split("\t")[1] != "7"]
    seg.write_text("\n".join([*kept, amp]) + "\n")
    build_reference(raw, out, FakeBackend())
    store = ReferenceStore.load(out, all_features=True)
    v = store.values
    row = v[(v.case == "TCGA-A") & (v.feature == "regions.amplification.EGFR")]
    assert len(row) == 1
    assert float(row.value.iloc[0]) == length - 1
    assert not v[v.feature.str.startswith("regions.deep_deletion.")].shape[0]
    assert not v[(v.case == "TCGA-B") & v.feature.str.startswith("regions.")].shape[0]


def test_manifest_records_git_commit(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    raw, out = tmp_path / "raw", tmp_path / "ref"
    write_raw(raw)
    monkeypatch.setattr("onca.reference.build._git_commit", lambda: "abc123")
    manifest = build_reference(raw, out, FakeBackend())
    assert manifest.git_commit == "abc123"
    assert ReferenceStore.load(out, all_features=True).manifest.git_commit == "abc123"


def test_manifest_records_missing_files_and_build_options(tmp_path: Path) -> None:
    """REF-2 and REF-5: a short cohort must be visible in the manifest."""
    raw, out = tmp_path / "raw", tmp_path / "ref"
    write_raw(raw)
    full = build_reference(raw, out, FakeBackend())
    assert (full.n_missing_segments, full.limit, full.cin_signatures) == (0, None, True)
    (raw / "segments" / "TCGA-B.segments.txt").unlink()
    short = build_reference(raw, out, None, limit=2)
    assert (short.n_missing_segments, short.limit, short.cin_signatures) == (1, 2, False)
    assert ReferenceStore.load(out).manifest == short


def test_interrupted_rebuild_keeps_the_old_reference(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    raw, out = tmp_path / "raw", tmp_path / "ref"
    write_raw(raw)
    build_reference(raw, out, FakeBackend())
    before = {p.name: p.read_bytes() for p in out.iterdir()}

    def cut_short(_df: pd.DataFrame, path: Path, **_kw: object) -> None:
        Path(path).write_bytes(b"PAR1 half")
        raise KeyboardInterrupt

    monkeypatch.setattr(pd.DataFrame, "to_parquet", cut_short)
    with pytest.raises(KeyboardInterrupt):
        build_reference(raw, out, FakeBackend())
    assert {n: (out / n).read_bytes() for n in before} == before
