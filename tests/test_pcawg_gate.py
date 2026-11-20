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
