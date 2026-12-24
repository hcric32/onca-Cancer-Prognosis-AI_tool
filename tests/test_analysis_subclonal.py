"""Subclonal evidence in the analysis run, results.json, the evidence bundle and the CLI."""

from __future__ import annotations

import json
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
from typer.testing import CliRunner

from onca.agent.pseudonyms import Pseudonyms
from onca.agent.summaries import build_summary
from onca.cli import app
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.bundle import (
    EvidenceError,
    read_bundle,
    write_bundle,
    write_rebuilt_bundle,
)
from onca.evidence.ensure import ensure_bundle
from onca.ingest.mutations import SNV, MutationSet
from onca.results import AnalysisResults, read_results, write_results
from onca.subclonal import backend
from onca.subclonal import evidence as ev
from onca.tools.registry import default_tools
from tests.helpers import busy_profile, make_profile
from tests.subclonal.helpers import fit_table, mutations, profile
from tests.test_cin_signatures import FakeBackend

runner = CliRunner()
DATA = Path(__file__).parent / "data"


class Fake:
    def __init__(self) -> None:
        self.calls: list[pd.DataFrame] = []

    def __call__(self, table: pd.DataFrame, *a: Any, **k: Any) -> pd.DataFrame:
        self.calls.append(table)
        n = len(table)
        k1 = n * 7 // 10
        rows = [
            {
                "mutation_id": mid,
                "sample_id": "t",
                "cluster_id": 0 if i < k1 else 1,
                "cellular_prevalence": 1.0 if i < k1 else 0.5,
                "ccf": 1.0 if i < k1 else 0.5,
            }
            for i, mid in enumerate(table["mutation_id"])
        ]
        return pd.DataFrame(rows)


def _analyse(ms: MutationSet | None, **kw: Any) -> tuple[AnalysisResults, Any]:
    return run_analysis_with_evidence(
        profile(), default_tools(FakeBackend()), "BRCA", mutations=ms, **kw
    )


def test_no_mutations_gives_none() -> None:
    results, bundle = run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))
    assert results.subclonal is None
    assert bundle.tables["snvs"] == []


def test_mutations_saved_and_reloaded(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    fake = Fake()
    monkeypatch.setattr(backend, "run_pyclone", fake)
    results, _ = _analyse(mutations(150), assay="wgs")
    assert results.subclonal is not None
    assert results.subclonal.answer == "yes"
    assert results.subclonal.assay == "wgs"
    path = tmp_path / "results.json"
    write_results(results, path)
    assert read_results(path).subclonal == results.subclonal


def test_old_results_without_subclonal_load() -> None:
    data = json.loads((DATA / "results_pre_qc.json").read_text())
    assert "subclonal" not in data
    assert AnalysisResults.model_validate(data).subclonal is None


def test_user_purity_flag_recorded(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(backend, "run_pyclone", Fake())
    caller, _ = _analyse(mutations(150))
    user, _ = _analyse(mutations(150), user_purity=True)
    assert caller.subclonal is not None and caller.subclonal.purity_source == "caller"
    assert user.subclonal is not None and user.subclonal.purity_source == "user"


def test_join_notes_reach_ingest_notes(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(backend, "run_pyclone", Fake())
    outside = tuple(
        SNV(chromosome="1", position=300_000_000 + i, ref="A", alt="C", ref_count=75, alt_count=25)
        for i in range(200)
    )
    base = mutations(150)
    ms = base.model_copy(update={"snvs": base.snvs + outside})
    results, _ = _analyse(ms)
    assert any(n.startswith("Dropped 200 SNVs") for n in results.ingest_notes)
    assert any(n.startswith("Only 43%") for n in results.ingest_notes)
    assert results.subclonal is not None
    assert results.subclonal.notes == [
        n for n in results.ingest_notes if n.startswith(("Dropped", "Only"))
    ]


def test_snvs_table_written_not_in_chat_summary(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(backend, "run_pyclone", Fake())
    ms = mutations(150, start=123_456_700)
    prof = make_profile([("1", 1, 200_000_000, 2.0, 1.0, 1.0)], purity=0.5, ploidy=2.0)
    results, bundle = run_analysis_with_evidence(
        prof, default_tools(FakeBackend()), "BRCA", mutations=ms
    )
    rows = bundle.tables["snvs"]
    assert len(rows) == 150
    assert set(rows[0]) == {
        "chromosome", "position", "ref", "alt", "ref_count", "alt_count",
        "major_cn", "minor_cn", "ccf",
    }  # fmt: skip
    assert rows[0]["position"] == 123_456_700 and rows[0]["ccf"] in (0.5, 1.0)
    rp = tmp_path / "results.json"
    write_results(results, rp)
    ev_dir = write_bundle(bundle, tmp_path, rp)
    back = read_bundle(ev_dir, rp)
    assert back.manifest.tables["snvs"].rows == 150
    assert "123456700" in (ev_dir / "snvs.csv").read_text()
    summary, values = build_summary(results, Pseudonyms())
    blob = summary.model_dump_json() + json.dumps({k: v.model_dump() for k, v in values.items()})
    assert "1234567" not in blob
    assert "123456700" not in rp.read_text()


def test_snvs_ccf_empty_when_no_fit() -> None:
    fake = Fake()
    out, table = ev.subclonal_with_table(profile(), mutations(50), 2.0, None, "wgs", run=fake)
    assert out.answer == "not_enough_data" and fake.calls == []
    assert table is not None and len(table) == 50 and table["ccf"].isna().all()
    none_out, none_table = ev.subclonal_with_table(
        profile(purity=None), mutations(50), 2.0, None, "wgs", run=fake
    )
    assert none_table is None and none_out.n_snvs == 50


def test_compute_subclonal_returns_first_of_pair() -> None:
    fake = Fake()
    a = ev.compute_subclonal(profile(), mutations(150), 2.0, None, "wgs", run=fake)
    b, table = ev.subclonal_with_table(profile(), mutations(150), 2.0, None, "wgs", run=fake)
    assert a == b and table is not None and table["ccf"].notna().all()


def test_low_overlap_flag_from_value_not_text(monkeypatch: pytest.MonkeyPatch) -> None:
    from onca.subclonal import convert

    outside = tuple(
        SNV(chromosome="1", position=300_000_000 + i, ref="A", alt="C", ref_count=75, alt_count=25)
        for i in range(200)
    )
    base = mutations(150)
    ms = base.model_copy(update={"snvs": base.snvs + outside})
    out = ev.compute_subclonal(profile(), ms, 2.0, None, "wgs", run=Fake())
    assert "low_snv_overlap" in out.qc_flags
    assert not out.validated and not out.clonal_fraction_validated
    assert out.n_snvs == 150  # joined count, not the 350 read
    # a rewording of the note must not change the flag
    real = convert.join_with_overlap

    def reworded(*a: Any, **k: Any) -> Any:
        table, notes, overlap = real(*a, **k)
        return table, [n.replace("Only", "Merely") for n in notes], overlap

    monkeypatch.setattr(ev, "join_with_overlap", reworded)
    out = ev.compute_subclonal(profile(), ms, 2.0, None, "wgs", run=Fake())
    assert "low_snv_overlap" in out.qc_flags
    assert not out.validated and not out.clonal_fraction_validated
    # a note that begins with "Only " for another reason does not raise the flag
    monkeypatch.setattr(
        ev,
        "join_with_overlap",
        lambda *a, **k: (real(*a, **k)[0], ["Only a note."], 1.0),
    )
    out = ev.compute_subclonal(profile(), mutations(150), 2.0, None, "wgs", run=Fake())
    assert "low_snv_overlap" not in out.qc_flags


def test_n_snvs_is_joined_count_on_every_path_after_join() -> None:
    ms = mutations(50)
    outside = tuple(
        SNV(chromosome="1", position=300_000_000 + i, ref="A", alt="C", ref_count=75, alt_count=25)
        for i in range(10)
    )
    ms = ms.model_copy(update={"snvs": ms.snvs + outside})
    few = ev.compute_subclonal(profile(), ms, 2.0, None, "wgs", run=Fake())
    assert few.n_snvs == 50 and "Too few SNVs to judge (50;" in few.reasons[0]
    qc_fail = ev.compute_subclonal(profile(purity=None), ms, 2.0, None, "wgs", run=Fake())
    assert qc_fail.n_snvs == 60  # raw count before any join
    full = mutations(150)
    full = full.model_copy(update={"snvs": full.snvs + outside})
    fit = ev.compute_subclonal(profile(), full, 2.0, None, "wgs", run=Fake())
    assert fit.n_snvs == 150


def test_pyclone_version_kept_when_fit_ran(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(backend, "pyclone_version", lambda: "0.2.0")
    collapse = lambda t, *a, **k: fit_table((len(t), 0.8))  # noqa: E731
    out = ev.compute_subclonal(profile(), mutations(150), 2.0, None, "wgs", run=collapse)
    assert out.answer == "not_enough_data" and out.pyclone_version == "0.2.0"
    ok = ev.compute_subclonal(profile(), mutations(150), 2.0, None, "wgs", run=Fake())
    assert ok.pyclone_version == "0.2.0"
    few = ev.compute_subclonal(profile(), mutations(50), 2.0, None, "wgs", run=Fake())
    assert few.pyclone_version is None


# --- CLI ------------------------------------------------------------------------------------


def _segments(tmp_path: Path) -> Path:
    seg = tmp_path / "t.tsv"
    seg.write_text(
        "chromosome\tstart\tend\ttotal_cn\tmajor_cn\tminor_cn\n"
        "1\t1\t248956422\t2\t1\t1\n2\t1\t242193529\t3\t2\t1\n"
    )
    return seg


def _maf(tmp_path: Path, n: int = 150) -> Path:
    lines = [
        "Hugo_Symbol\tChromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\t"
        "Tumor_Sample_Barcode\tt_ref_count\tt_alt_count"
    ]
    lines += [f"G{i}\tchr1\t{1000 + i}\tA\tC\tT1\t75\t25" for i in range(n)]
    path = tmp_path / "m.maf"
    path.write_text("\n".join(lines) + "\n")
    return path


def _cli(tmp_path: Path, *extra: str) -> Any:
    return runner.invoke(
        app,
        [
            "analyse", str(_segments(tmp_path)), "--build", "hg38", "--cancer-type", "BRCA",
            "--out", str(tmp_path / "out"), *extra,
        ],
    )  # fmt: skip


def test_cli_mutations_and_assay_flags(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    monkeypatch.setattr(backend, "run_pyclone", Fake())
    result = _cli(
        tmp_path, "--mutations", str(_maf(tmp_path)), "--assay", "exome", "--purity", "0.6"
    )
    assert result.exit_code == 0, result.output
    data = json.loads((tmp_path / "out" / "results.json").read_text())
    assert data["subclonal"]["assay"] == "exome"
    assert data["subclonal"]["purity_source"] == "user"
    assert data["subclonal"]["answer"] == "yes"
    assert (tmp_path / "out" / "evidence" / "snvs.csv").exists()


def test_cli_without_mutations_has_no_subclonal(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    result = _cli(tmp_path)
    assert result.exit_code == 0, result.output
    assert json.loads((tmp_path / "out" / "results.json").read_text())["subclonal"] is None


def test_cli_bad_assay_is_input_error(tmp_path: Path) -> None:
    result = _cli(tmp_path, "--mutations", str(_maf(tmp_path)), "--assay", "bogus")
    assert result.exit_code == 2


def test_cli_mutation_error_is_plain(tmp_path: Path) -> None:
    vcf = tmp_path / "m.vcf"
    shutil.copy(DATA / "mutations_mutect2.vcf.txt", vcf)
    result = _cli(tmp_path, "--mutations", str(vcf))
    assert result.exit_code == 2
    assert "Input problem" in result.stderr
    assert "NORMAL" in result.stderr and "TUMOR" in result.stderr
    assert "Traceback" not in result.output


def test_cli_mutation_build_mismatch_refused(tmp_path: Path) -> None:
    maf = tmp_path / "m.maf"
    rows = [
        "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\t"
        "t_ref_count\tt_alt_count\tNCBI_Build"
    ]
    rows += [f"chr1\t{1000 + i}\tA\tC\t75\t25\tGRCh37" for i in range(150)]
    maf.write_text("\n".join(rows) + "\n")
    result = _cli(tmp_path, "--mutations", str(maf))
    assert result.exit_code == 2
    assert "Input problem" in result.stderr
    assert "GRCh37" in result.stderr and "GRCh38" in result.stderr
    assert not (tmp_path / "out" / "results.json").exists()


def test_cli_mutation_sample_flag(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    vcf = tmp_path / "m.vcf"
    shutil.copy(DATA / "mutations_mutect2.vcf.txt", vcf)
    result = _cli(
        tmp_path, "--mutations", str(vcf), "--mutation-sample", "TUMOR", "--purity", "0.5"
    )
    assert result.exit_code == 0, result.output
    data = json.loads((tmp_path / "out" / "results.json").read_text())
    assert data["subclonal"]["answer"] == "not_enough_data"


def test_cli_keeps_mutation_reader_notes(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    from onca import cli as cli_mod

    real = cli_mod.read_mutations

    def noted(*a: object, **k: object) -> object:
        return real(*a, **k).model_copy(update={"notes": ("Reader note for the test.",)})  # type: ignore[arg-type]

    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    monkeypatch.setattr(backend, "run_pyclone", Fake())
    monkeypatch.setattr(cli_mod, "read_mutations", noted)
    result = _cli(tmp_path, "--mutations", str(_maf(tmp_path)), "--purity", "0.6")
    assert result.exit_code == 0, result.output
    data = json.loads((tmp_path / "out" / "results.json").read_text())
    assert "Reader note for the test." in data["ingest_notes"]
    assert result.output.count("Note: Reader note for the test.") == 1


def _analysed_with_snvs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Path, Path]:
    """(results.json, evidence folder) of a CLI analysis whose snvs.csv holds 150 fitted rows."""
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    monkeypatch.setattr(backend, "run_pyclone", Fake())
    result = _cli(tmp_path, "--mutations", str(_maf(tmp_path)), "--purity", "0.6")
    assert result.exit_code == 0, result.output
    rp, folder = tmp_path / "out" / "results.json", tmp_path / "out" / "evidence"
    assert len((folder / "snvs.csv").read_text().splitlines()) == 151
    return rp, folder


def _rebuild(tmp_path: Path, rp: Path) -> Any:
    return runner.invoke(app, ["evidence", "build", str(rp), "--input", str(tmp_path / "t.tsv")])


def _edit_manifest(folder: Path, **changes: Any) -> None:
    path = folder / "manifest.json"
    path.write_text(json.dumps(json.loads(path.read_text()) | changes))


def test_evidence_build_keeps_the_snv_rows(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    rp, folder = _analysed_with_snvs(tmp_path, monkeypatch)
    before = (folder / "snvs.csv").read_bytes()
    out = _rebuild(tmp_path, rp)
    assert out.exit_code == 0, out.output
    assert (folder / "snvs.csv").read_bytes() == before
    assert read_bundle(folder, rp).manifest.tables["snvs"].rows == 150


def test_ensure_bundle_keeps_the_snv_rows(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    rp, folder = _analysed_with_snvs(tmp_path, monkeypatch)
    before = (folder / "snvs.csv").read_bytes()
    _edit_manifest(folder, schema_version="1")
    (folder / "arms.csv").unlink()  # another table is damaged; the SNV rows are not
    bundle = ensure_bundle(rp, read_results(rp), tmp_path / "t.tsv")
    assert len(bundle.tables["snvs"]) == 150 and bundle.manifest.tables["snvs"].rows == 150
    assert (folder / "snvs.csv").read_bytes() == before


@pytest.mark.parametrize("harm", ["other_results", "no_manifest", "lost_row", "cut_row", "edited"])
def test_rebuild_refuses_to_delete_snv_rows_it_cannot_match(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, harm: str
) -> None:
    rp, folder = _analysed_with_snvs(tmp_path, monkeypatch)
    table = folder / "snvs.csv"
    if harm == "other_results":
        _edit_manifest(folder, results_sha256="0" * 64)
    elif harm == "no_manifest":
        (folder / "manifest.json").unlink()
    elif harm == "lost_row":
        table.write_text("\n".join(table.read_text().splitlines()[:-1]) + "\n")
    elif harm == "edited":
        table.write_text(table.read_text().replace(",75,25,", ",70,30,", 1))
    else:
        table.write_text(table.read_text().rstrip("\n").rsplit(",", 2)[0] + "\n")
    before = table.read_bytes()
    out = _rebuild(tmp_path, rp)
    assert out.exit_code == 1 and "snvs.csv" in out.output and "mutations file" in out.output
    assert table.read_bytes() == before
    with pytest.raises(EvidenceError, match=r"snvs\.csv"):
        (folder / "arms.csv").unlink()
        ensure_bundle(rp, read_results(rp), tmp_path / "t.tsv")
    assert table.read_bytes() == before


def test_evidence_build_says_when_the_snv_rows_are_already_gone(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    rp, folder = _analysed_with_snvs(tmp_path, monkeypatch)
    shutil.rmtree(folder)
    out = _rebuild(tmp_path, rp)
    assert out.exit_code == 0 and "snvs.csv is empty" in out.output


def test_evidence_build_without_mutations_says_nothing_about_snvs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    assert _cli(tmp_path).exit_code == 0
    out = _rebuild(tmp_path, tmp_path / "out" / "results.json")
    assert out.exit_code == 0 and "snvs" not in out.output


def test_rebuilds_at_once_leave_a_whole_bundle(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    rp, folder = _analysed_with_snvs(tmp_path, monkeypatch)
    before = (folder / "snvs.csv").read_bytes()
    bundle, results = read_bundle(folder, rp), read_results(rp)
    with ThreadPoolExecutor(4) as pool:
        jobs = [pool.submit(write_rebuilt_bundle, bundle, rp, results) for _ in range(40)]
        assert all(len(j.result().tables["snvs"]) == 150 for j in jobs)
    assert len(read_bundle(folder, rp).tables["snvs"]) == 150
    assert (folder / "snvs.csv").read_bytes() == before
