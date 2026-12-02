"""Tests for the PCAWG open-bucket listing (mock transport, no network)."""

import httpx
import pytest

from scripts.validation.pcawg_gate import GateError, list_open_prefix

NS = "http://s3.amazonaws.com/doc/2006-03-01/"


def _page(keys: list[tuple[str, int]], token: str | None) -> str:
    items = "".join(f"<Contents><Key>{k}</Key><Size>{s}</Size></Contents>" for k, s in keys)
    tail = (
        f"<IsTruncated>true</IsTruncated><NextContinuationToken>{token}</NextContinuationToken>"
        if token
        else "<IsTruncated>false</IsTruncated>"
    )
    return f'<?xml version="1.0"?><ListBucketResult xmlns="{NS}">{items}{tail}</ListBucketResult>'


def test_list_open_prefix_follows_continuation_token() -> None:
    seen: list[dict[str, str]] = []

    def handler(request: httpx.Request) -> httpx.Response:
        params = dict(request.url.params)
        seen.append(params)
        if "continuation-token" not in params:
            return httpx.Response(200, text=_page([("P/a.txt", 10), ("P/b.txt", 20)], "tok1"))
        assert params["continuation-token"] == "tok1"
        return httpx.Response(200, text=_page([("P/c.txt", 30)], None))

    with httpx.Client(transport=httpx.MockTransport(handler)) as client:
        rows = list_open_prefix(client, "P/")
    assert rows == [
        {"key": "P/a.txt", "size": 10},
        {"key": "P/b.txt", "size": 20},
        {"key": "P/c.txt", "size": 30},
    ]
    assert seen[0]["prefix"] == "P/" and seen[0]["list-type"] == "2"


def test_list_open_prefix_403_raises_gate_error() -> None:
    client = httpx.Client(transport=httpx.MockTransport(lambda r: httpx.Response(403)))
    with pytest.raises(GateError, match=r"refused the listing \(HTTP 403\)"):
        list_open_prefix(client, "P/")


def test_select_downloads_includes_snv_and_biospecimen_files() -> None:
    from scripts.validation.pcawg_gate import select_downloads

    tgz = "PCAWG/consensus_snv_indel/final_consensus_snv_indel_passonly_icgc.public.tgz"
    keys = [
        f"PCAWG/{k}"
        for k in (
            "consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz",
            "consensus_snv_indel/README.md",
            "donors_and_biospecimens/pcawg_sample_sheet.tsv",
            "donors_and_biospecimens/pcawg-exclusion-list.xlsx",
            "donors_and_biospecimens/pcawg-grey-list.xlsx",
            "clinical_and_histology/pcawg_donor_clinical_August2016_v9.xlsx",
            "clinical_and_histology/README.md",
        )
    ] + [tgz]
    got = {d["key"] for d in select_downloads([{"key": k, "size": 1} for k in keys])}
    assert got == set(keys) - {tgz}


def test_fetch_gritic_rejects_checksum_mismatch(tmp_path) -> None:
    from scripts.validation.pcawg_gate import fetch_gritic

    url = "https://zenodo.org/api/records/12010145/files/PCAWG_timing_data.zip/content"
    record = {
        "files": [
            {
                "key": "PCAWG_timing_data.zip",
                "size": 5,
                "checksum": "md5:" + "0" * 32,
                "links": {"self": url},
            }
        ]
    }

    def handler(request: httpx.Request) -> httpx.Response:
        if request.url.path.endswith("/records/12010145"):
            return httpx.Response(200, json=record)
        return httpx.Response(200, content=b"hello")

    client = httpx.Client(transport=httpx.MockTransport(handler))
    with pytest.raises(GateError, match="checksum"):
        fetch_gritic(client, tmp_path)


def test_fetch_gritic_accepts_matching_checksum(tmp_path) -> None:
    import hashlib

    from scripts.validation.pcawg_gate import fetch_gritic

    url = "https://zenodo.org/api/records/12010145/files/PCAWG_timing_data.zip/content"
    record = {
        "files": [
            {
                "key": "PCAWG_timing_data.zip",
                "size": 5,
                "checksum": "md5:" + hashlib.md5(b"hello").hexdigest(),
                "links": {"self": url},
            }
        ]
    }

    def handler(request: httpx.Request) -> httpx.Response:
        if request.url.path.endswith("/records/12010145"):
            return httpx.Response(200, json=record)
        return httpx.Response(200, content=b"hello")

    with httpx.Client(transport=httpx.MockTransport(handler)) as client:
        path = fetch_gritic(client, tmp_path)
    assert path == tmp_path / "gritic" / "PCAWG_timing_data.zip"
    assert path.read_bytes() == b"hello"
