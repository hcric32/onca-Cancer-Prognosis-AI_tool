import hashlib
import json
from pathlib import Path

import httpx
import pytest

from onca.reference.gdc_pairs import (
    PER_STRATUM,
    fetch_listing,
    fetch_pairs,
    select_pairs,
    select_recurrence_pairs,
)


def hit(case: str, project: str, sample: str, kind: str, file_id: str) -> dict[str, object]:
    return {
        "file_id": file_id,
        "md5sum": "0" * 32,
        "cases": [
            {
                "submitter_id": case,
                "project": {"project_id": project},
                "samples": [
                    {
                        "submitter_id": f"{case}-10A",
                        "sample_type": "Blood Derived Normal",
                        "tissue_type": "Normal",
                    },
                    {"submitter_id": sample, "sample_type": kind, "tissue_type": "Tumor"},
                ],
            }
        ],
    }


def pair(case: str, project: str, other: str, n: int = 0) -> list[dict[str, object]]:
    code = "06A" if other == "Metastatic" else "02A"
    return [
        hit(case, project, f"{case}-01A", "Primary Tumor", f"f{n}a-{case}"),
        hit(case, project, f"{case}-{code}", other, f"f{n}b-{case}"),
    ]


def test_picks_six_of_each_stratum_round_robin_by_project() -> None:
    hits: list[dict[str, object]] = []
    for i in range(4):
        hits += pair(f"TCGA-AA-000{i}", "TCGA-BRCA", "Metastatic")
        hits += pair(f"TCGA-BB-000{i}", "TCGA-SKCM", "Metastatic")
        hits += pair(f"TCGA-CC-000{i}", "TCGA-OV", "Recurrent Tumor")
        hits += pair(f"TCGA-DD-000{i}", "TCGA-GBM", "Recurrent Tumor")
    picks = select_pairs(hits)
    met = [p for p in picks if p.stratum == "metastasis"]
    rec = [p for p in picks if p.stratum == "recurrence"]
    assert len(met) == len(rec) == PER_STRATUM
    assert [p.case for p in met] == [
        "TCGA-AA-0000",
        "TCGA-BB-0000",
        "TCGA-AA-0001",
        "TCGA-BB-0001",
        "TCGA-AA-0002",
        "TCGA-BB-0002",
    ]
    assert met[0].cancer_type == "BRCA" and met[0].primary.sample.endswith("-01A")
    assert met[0].other.sample_type == "Metastatic"


def test_selection_ignores_input_order() -> None:
    hits = pair("TCGA-AA-0002", "TCGA-BRCA", "Metastatic") + pair(
        "TCGA-AA-0001", "TCGA-BRCA", "Metastatic"
    )
    assert [p.case for p in select_pairs(hits)] == [p.case for p in select_pairs(hits[::-1])]


def test_excluded_cases() -> None:
    two_primaries = [
        hit("TCGA-EE-0001", "TCGA-BRCA", "TCGA-EE-0001-01A", "Primary Tumor", "x1"),
        hit("TCGA-EE-0001", "TCGA-BRCA", "TCGA-EE-0001-01B", "Primary Tumor", "x2"),
    ]
    three = [
        *pair("TCGA-EE-0002", "TCGA-BRCA", "Metastatic"),
        hit("TCGA-EE-0002", "TCGA-BRCA", "TCGA-EE-0002-02A", "Recurrent Tumor", "x3"),
    ]
    new_primary = [
        hit("TCGA-EE-0003", "TCGA-BRCA", "TCGA-EE-0003-01A", "Primary Tumor", "x4"),
        hit("TCGA-EE-0003", "TCGA-BRCA", "TCGA-EE-0003-05A", "Additional - New Primary", "x5"),
    ]
    assert select_pairs(two_primaries + three + new_primary) == []


def test_a_sample_with_two_files_uses_the_first_file_id() -> None:
    hits = [
        *pair("TCGA-AA-0001", "TCGA-BRCA", "Metastatic"),
        hit("TCGA-AA-0001", "TCGA-BRCA", "TCGA-AA-0001-01A", "Primary Tumor", "a-earlier"),
    ]
    assert select_pairs(hits)[0].primary.file_id == "a-earlier"


def test_fetch_verifies_md5(tmp_path: Path) -> None:
    body = b"GDC_Aliquot\tChromosome\n"
    good = hashlib.md5(body).hexdigest()
    hits = pair("TCGA-AA-0001", "TCGA-BRCA", "Metastatic")
    for h in hits:
        h["md5sum"] = good
    picks = select_pairs(hits)
    client = httpx.Client(
        transport=httpx.MockTransport(lambda req: httpx.Response(200, content=body))
    )
    dest = fetch_pairs(picks, tmp_path, client)
    assert (dest / "TCGA-AA-0001" / "TCGA-AA-0001-01A.seg.txt").read_bytes() == body
    for h in hits:
        h["md5sum"] = "f" * 32
    with pytest.raises(ValueError, match="checksum mismatch"):
        fetch_pairs(select_pairs(hits), tmp_path / "bad", client)
    assert not list((tmp_path / "bad").rglob("*.seg.txt"))


def test_fetch_pairs_finds_the_committed_list_from_any_folder(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from typer.testing import CliRunner

    from onca.cli import app
    from onca.reference import gdc_pairs

    committed = Path(__file__).parent / "compare" / "gdc_pairs.json"
    assert committed.resolve() == gdc_pairs.COMMITTED_PAIRS
    seen: list[int] = []
    monkeypatch.setattr(
        gdc_pairs, "fetch_pairs", lambda picks, dest: seen.append(len(picks)) or dest
    )
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path / "data"))
    monkeypatch.chdir(tmp_path)  # not the repository root
    r = CliRunner().invoke(app, ["validation", "fetch-pairs"])
    assert r.exit_code == 0, r.output
    assert seen == [len(gdc_pairs.load_picks(committed))]
    monkeypatch.setattr(gdc_pairs, "COMMITTED_PAIRS", tmp_path / "gone.json")
    r = CliRunner().invoke(app, ["validation", "fetch-pairs"])
    assert r.exit_code == 1 and "--pairs" in r.output


def test_recurrence_pairs_keep_only_cases_with_both_sample_types() -> None:
    hits = [
        *pair("TCGA-AA-0001", "TCGA-OV", "Recurrent Tumor"),
        *pair("TCGA-AA-0002", "TCGA-GBM", "Recurrent Tumor"),
        *pair("TCGA-AA-0003", "TCGA-BRCA", "Metastatic"),  # no recurrence: not a relapse pair
        hit("TCGA-AA-0004", "TCGA-OV", "TCGA-AA-0004-01A", "Primary Tumor", "p-only"),
        hit("TCGA-AA-0005", "TCGA-OV", "TCGA-AA-0005-02A", "Recurrent Tumor", "r-only"),
    ]
    picks = select_recurrence_pairs(hits, assume_open=True)
    assert [p.case for p in picks] == ["TCGA-AA-0002", "TCGA-AA-0001"]  # project, then case
    assert all(p.stratum == "recurrence" for p in picks)
    assert [p.cancer_type for p in picks] == ["GBM", "OV"]
    assert picks[0].primary.sample_type == "Primary Tumor"
    assert picks[0].other.sample_type == "Recurrent Tumor"


def test_recurrence_pairs_are_not_capped_and_ignore_input_order() -> None:
    hits: list[dict[str, object]] = []
    for i in range(PER_STRATUM + 4):
        hits += pair(f"TCGA-AA-{i:04d}", "TCGA-OV", "Recurrent Tumor")
    picks = select_recurrence_pairs(hits, assume_open=True)
    assert len(picks) == PER_STRATUM + 4
    assert picks == select_recurrence_pairs(hits[::-1], assume_open=True)


def test_recurrence_pairs_need_open_access_files() -> None:
    hits = pair("TCGA-AA-0001", "TCGA-OV", "Recurrent Tumor")
    assert select_recurrence_pairs(hits) == []  # no access field: not assumed open
    assert len(select_recurrence_pairs(hits, assume_open=True)) == 1
    hits[1]["access"] = "controlled"
    assert select_recurrence_pairs(hits, assume_open=True) == []
    hits[1]["access"] = "open"
    hits[0]["access"] = "open"
    assert len(select_recurrence_pairs(hits)) == 1


def test_fetch_listing_open_only_filters_on_access() -> None:
    seen: list[dict[str, object]] = []

    def handler(req: httpx.Request) -> httpx.Response:
        seen.append(json.loads(req.url.params["filters"]))
        return httpx.Response(200, json={"data": {"hits": []}})

    client = httpx.Client(transport=httpx.MockTransport(handler))
    fetch_listing(client)
    fetch_listing(client, open_only=True)
    access = {"op": "=", "content": {"field": "access", "value": "open"}}
    assert access not in seen[0]["content"]  # type: ignore[operator]
    assert access in seen[1]["content"]  # type: ignore[operator]


def test_recurrence_pairs_with_extra_samples_use_lowest_sample_ids() -> None:
    hits = [
        *pair("TCGA-AA-0001", "TCGA-OV", "Recurrent Tumor"),
        hit("TCGA-AA-0001", "TCGA-OV", "TCGA-AA-0001-02B", "Recurrent Tumor", "late"),
        hit("TCGA-AA-0001", "TCGA-OV", "TCGA-AA-0001-06A", "Metastatic", "met"),
    ]
    (only,) = select_recurrence_pairs(hits, assume_open=True)
    assert only.other.sample == "TCGA-AA-0001-02A"
    assert only.primary.sample == "TCGA-AA-0001-01A"
