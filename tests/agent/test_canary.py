"""Canary tests (M1b §9): unique strings planted in every sensitive field must never appear
in any request the model receives — across report, chat, re-runs and reference comparisons."""

import dataclasses
import json
import re
from pathlib import Path

import pytest

from onca.agent.audit import AuditLog
from onca.agent.chat import ChatSession
from onca.agent.compare_chat import ComparisonSession, load_chat_comparison
from onca.agent.egress import EgressGate
from onca.agent.model import FakeModel, ToolCall, text_response, tool_response
from onca.agent.report import ReportAgent
from onca.analysis import run_analysis
from onca.evidence.bundle import read_bundle
from onca.evidence.model import EvidenceBundle
from onca.results import AnalysisResults, read_results
from onca.tools.base import ToolStatus
from onca.tools.registry import default_tools
from tests.agent.support import answer_json, claim, draft_json, small_store
from tests.agent.test_compare_chat import _comparison
from tests.compare.helpers import analysed, base_specs
from tests.helpers import busy_profile
from tests.test_cin_signatures import FakeBackend

CANARIES = {
    "label": "CANARY-LBL-91f2c7",
    "sha": "ca7a" * 16,
    "fmt": "CANARY-FMT-55e1",
    "note": "CANARY-NOTE in /home/canary-user/CANARY-PATH-3b9d.tsv",
    "path": "/tmp/CANARY-INPUT-8d4e/segs.tsv",
}
SKIP_CANARY = "CANARY-SKIP-77aa in /srv/CANARY-SKIPPATH-12bc/x.tsv"


def canary_case() -> tuple:  # type: ignore[type-arg]
    profile = busy_profile().model_copy(
        update={
            "sample_label": CANARIES["label"],
            "input_sha256": CANARIES["sha"],
            "source_format": CANARIES["fmt"],
            "ingest_notes": (CANARIES["note"],),
        }
    )
    results = run_analysis(
        profile, default_tools(FakeBackend()), cancer_type="BRCA", reference=small_store()
    )
    return profile, results


def canary_bundle() -> EvidenceBundle:
    """The evidence bundle of the canary profile: report requests carry its finding index."""
    from onca.evidence.build import run_analysis_with_evidence

    profile, _ = canary_case()
    _, bundle = run_analysis_with_evidence(
        profile,
        default_tools(FakeBackend()),
        cancer_type="BRCA",
        reference=small_store(),
        sensitivity=False,
    )
    assert bundle is not None
    return bundle


def with_skipped_reason(results: AnalysisResults) -> AnalysisResults:
    loh = results.tool_results["loh"].model_copy(
        update={"status": ToolStatus.SKIPPED, "reason": SKIP_CANARY, "data": {}, "summary": None}
    )
    return results.model_copy(update={"tool_results": {**results.tool_results, "loh": loh}})


def assert_no_canary(fake: FakeModel, *extra: str) -> None:
    blob = "\n".join(json.dumps(r.model_dump(mode="json")) for r in fake.requests)
    for value in (*CANARIES.values(), CANARIES["sha"][:12], "canary-user", *extra):
        assert value not in blob, value


def test_report_requests_carry_no_canary(tmp_path: Path) -> None:
    _, results = canary_case()
    fake = FakeModel(
        [text_response(draft_json(claim("Ploidy {ploidy.ploidy}.", ["r1", "ploidy"])))]
    )
    ReportAgent(EgressGate(fake, AuditLog(tmp_path))).generate(results, canary_bundle())
    assert len(fake.requests) == 1
    assert_no_canary(fake)


def test_skipped_reason_canary_never_reaches_report_request(tmp_path: Path) -> None:
    _, results = canary_case()
    results = with_skipped_reason(results)
    fake = FakeModel(
        [text_response(draft_json(claim("Ploidy {ploidy.ploidy}.", ["r1", "ploidy"])))]
    )
    ReportAgent(EgressGate(fake, AuditLog(tmp_path))).generate(results, canary_bundle())
    assert len(fake.requests) == 1
    assert_no_canary(fake, "CANARY-SKIP", "CANARY-SKIPPATH", "/srv/")


def test_skipped_reason_canary_never_reaches_chat_request(tmp_path: Path) -> None:
    profile, results = canary_case()
    results = with_skipped_reason(results)
    fake = FakeModel([text_response(answer_json(claim("Ploidy {ploidy.ploidy}.", ["r1"])))])
    session = ChatSession(results, EgressGate(fake, AuditLog(tmp_path)), profile=profile)
    session.ask("What is the ploidy?")
    assert len(fake.requests) == 1
    assert_no_canary(fake, "CANARY-SKIP", "CANARY-SKIPPATH", "/srv/")


def test_chat_reruns_and_comparisons_carry_no_canary(tmp_path: Path) -> None:
    profile, results = canary_case()
    rerun = ToolCall(
        id="a",
        name="rerun_analysis",
        input={"chromosomes": ["8", "17"], "ploidy": 2.0, "tools": None},
    )
    compare = ToolCall(id="b", name="compare_reference", input={"cancer_type": "OV"})
    fake = FakeModel(
        [
            tool_response([rerun]),
            text_response(
                answer_json(claim("Exploratory ploidy {x1:ploidy.ploidy}.", ["x1:ploidy.ploidy"]))
            ),
            tool_response([compare]),
            text_response(answer_json(claim("Versus OV {percentile:OV:ploidy.ploidy}.", ["r1"]))),
        ]
    )
    gate = EgressGate(fake, AuditLog(tmp_path))
    gate.protect(CANARIES["path"])
    session = ChatSession(
        results,
        gate,
        profile=profile,
        reference=small_store(),
        tools_factory=lambda: default_tools(FakeBackend()),
    )
    session.ask("Re-run on chromosomes 8 and 17 with ploidy 2")
    session.ask("And compared with ovarian tumours?")
    assert len(fake.requests) == 4
    assert_no_canary(fake)


# --- Wider chat: evidence lookups and comparison chat (wider-chat spec §1, §4, §12) ------------

BUNDLE_CANARY = "CANARY-BUNDLE-FIELD"


def _blob(fake: FakeModel) -> str:
    return "\n".join(json.dumps(r.model_dump(mode="json")) for r in fake.requests)


def _path_forms(tmp_path: Path) -> list[str]:
    """The path as written natively, with forward slashes, JSON-escaped (what a request blob
    holds on Windows) and its distinctive pytest directory name, which survives any quoting."""
    assert tmp_path.name.startswith("test_") and len(tmp_path.name) > 8
    return [str(tmp_path), tmp_path.as_posix(), json.dumps(str(tmp_path))[1:-1], tmp_path.name]


def _plant(bundle: EvidenceBundle, failed_id: str) -> EvidenceBundle:
    """Data the lookups never output: an extra field on every table row, and a failed
    finding whose reason names the canary."""
    tables = {
        t: [{**row, "canary_col": BUNDLE_CANARY} for row in rows]
        for t, rows in bundle.tables.items()
    }
    findings = [
        f.model_copy(update={"status": "failed", "reason": f"{BUNDLE_CANARY} at /home/x/in.seg"})
        if f.id == failed_id
        else f
        for f in bundle.findings
    ]
    return bundle.model_copy(update={"findings": findings, "tables": tables})


def _evidence_ids(bundle: EvidenceBundle) -> tuple[str, str]:
    """A region id, and a finding to fail (not wgd, the gene or a region)."""
    region = next(f.id for f in bundle.findings if f.id.startswith("region:amplification"))
    failed = next(
        f.id
        for f in bundle.findings
        if f.id not in ("wgd", "gene:CCND1") and not f.id.startswith("region:")
    )
    return region, failed


def _lookup_calls(region: str, failed: str, a: str | None, b: str | None) -> list[ToolCall]:
    return [
        ToolCall(id="1", name="evidence", input={"finding": "wgd", "tumour": a}),
        ToolCall(id="2", name="evidence", input={"finding": "gene:CCND1", "tumour": b}),
        ToolCall(id="3", name="evidence", input={"finding": region, "tumour": a}),
        ToolCall(id="4", name="evidence", input={"finding": failed, "tumour": b}),
        ToolCall(id="5", name="chromosome", input={"chromosome": "9", "tumour": a}),
        ToolCall(id="6", name="chromosome", input={"chromosome": "11", "tumour": b}),
    ]


def _tool_results(fake: FakeModel) -> list[dict]:  # type: ignore[type-arg]
    seen: dict[str, dict] = {}  # type: ignore[type-arg]
    for r in fake.requests:
        for m in r.messages:
            if isinstance(m["content"], list):
                for block in m["content"]:
                    if block.get("type") == "tool_result":
                        seen[block["tool_use_id"]] = block
    return list(seen.values())


def _local_canaries(results: AnalysisResults, saved: str, bundle: EvidenceBundle) -> list[str]:
    """Input hash, real result ids and a segment id, each proven present in the local data."""
    ids = [r.result_id for r in results.tool_results.values()]
    assert ids and all(i in saved for i in ids)
    assert results.input_sha256 in saved
    seg = bundle.tables["segments"][0]["segment_id"]
    assert re.fullmatch(r"seg\d{5}", seg)
    return [*ids, results.input_sha256, results.input_sha256[:12], seg]


def _assert_absent(fake: FakeModel, canaries: list[str]) -> None:
    blob = _blob(fake)
    for value in canaries:
        assert value not in blob, value
    assert re.search(r"seg\d{5}", blob) is None and "segment_id" not in blob


def test_single_tumour_evidence_chat_carries_no_canary(tmp_path: Path) -> None:
    results_path = analysed(tmp_path, "CANARY-LBL-1x")
    results = read_results(results_path)
    clean = read_bundle(results_path.parent / "evidence", results_path)
    region, failed = _evidence_ids(clean)
    bundle = _plant(clean, failed)
    saved = results_path.read_text()
    # Present locally, so the absences below can bite.
    assert "CANARY-LBL-1x" in saved and tmp_path.name in str(results_path)
    assert BUNDLE_CANARY in bundle.model_dump_json()
    local = _local_canaries(results, saved, bundle)
    fake = FakeModel(
        [
            tool_response(_lookup_calls(region, failed, None, None)),
            text_response(answer_json(claim("Done.", ["r1"]))),
        ]
    )
    session = ChatSession(results, EgressGate(fake, AuditLog(tmp_path / "audit")), bundle=bundle)
    assert session.bundle is not None and BUNDLE_CANARY in session.bundle.model_dump_json()
    session.ask("Walk me through the evidence.")
    assert len(fake.requests) == 2
    returned = _tool_results(fake)
    assert len(returned) == 6 and not any(b.get("is_error") for b in returned)
    _assert_absent(
        fake,
        ["CANARY-LBL-1x", *_path_forms(tmp_path), BUNDLE_CANARY, "canary_col", *local],
    )
    assert_no_canary(fake)


def test_comparison_chat_carries_no_canary(tmp_path: Path) -> None:
    path = _comparison(tmp_path, a="CANARY-LBL-1x", b="primary")
    cf, loaded = load_chat_comparison(path)
    region, failed = _evidence_ids(loaded[0].bundle)
    tumours = [dataclasses.replace(t, bundle=_plant(t.bundle, failed)) for t in loaded]
    # Present locally, so the absences below can bite.
    assert all(BUNDLE_CANARY in t.bundle.model_dump_json() for t in tumours)
    assert not any(BUNDLE_CANARY in t.bundle.model_dump_json() for t in loaded)
    saved = [Path(ref.results).read_text() for ref in cf.tumours]
    assert "CANARY-CMP-A" in saved[0] and "CANARY-CMP-B" in saved[1]
    comparison_text = path.read_text()
    assert "CANARY-LBL-1x" in comparison_text and tmp_path.name in comparison_text
    local = [
        v
        for t, text in zip(tumours, saved, strict=True)
        for v in _local_canaries(t.results, text, t.bundle)
    ]
    value_key = cf.pairs[0].values[0].key
    compare_calls = [
        ToolCall(id="7", name="compare_finding", input={"finding": "arm:8q", "pair": None}),
        ToolCall(id="8", name="compare_finding", input={"finding": value_key, "pair": None}),
    ]
    fake = FakeModel(
        [
            tool_response(_lookup_calls(region, failed, "A", "B")),
            text_response(answer_json(claim("Done.", ["r1"]))),
            tool_response(compare_calls),
            text_response(answer_json(claim("Done.", ["r1"]))),
        ]
    )
    session = ComparisonSession(cf, tumours, EgressGate(fake, AuditLog(tmp_path / "audit")))
    session.ask("Walk me through each tumour's evidence.")
    session.ask("Now compare an arm and a value.")
    assert len(fake.requests) == 4
    returned = _tool_results(fake)
    assert len(returned) == 8 and not any(b.get("is_error") for b in returned)
    _assert_absent(
        fake,
        [
            "CANARY-LBL-1x",
            "CANARY-CMP-A",
            "CANARY-CMP-B",
            *_path_forms(tmp_path),
            BUNDLE_CANARY,
            "canary_col",
            *local,
        ],
    )
    assert_no_canary(fake)


# --- Wider chat 4b: re-runs and draws (spec section 11 egress) ------------------------------

SPLIT_START = 50_123_457  # a boundary Onca never sends: chr5 has no region or listed gene there


def _split_chr5(specs: list) -> list:  # type: ignore[type-arg]
    out: list = []  # type: ignore[type-arg]
    for spec in specs:
        if spec[0] == "5":
            out += [
                ("5", spec[1], SPLIT_START - 1, *spec[3:]),
                ("5", SPLIT_START, spec[2], *spec[3:]),
            ]
        else:
            out.append(spec)
    return out


def _ws(base: Path, session_id: str):  # type: ignore[no-untyped-def]
    from onca.agent.workspace import ChatWorkspace

    return ChatWorkspace(base, session_id)


def test_nothing_identifying_leaves_through_reruns_or_draws(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from tests.agent import test_compare_reruns as cr
    from tests.agent import test_reruns as rr
    from tests.agent.test_draw import draw

    monkeypatch.setattr(rr, "base_specs", lambda: _split_chr5(base_specs()))
    monkeypatch.setattr(cr, "base_specs", lambda: _split_chr5(base_specs()))
    barcode = "TCGA-AB-1234-01A-11D-0001-01"
    session_id = "sesszq7k3w"
    for mod in (rr, cr):
        monkeypatch.setattr(mod, "ChatWorkspace", lambda base, _sid: _ws(base, session_id))
    done = text_response(answer_json())
    ev = ToolCall(id="e", name="evidence", input={"finding": "wgd", "run": "x1"})

    single_dir, cmp_dir = tmp_path / "single", tmp_path / "cmpchat"
    single_dir.mkdir()
    cmp_dir.mkdir()
    style = [{"option": "fig.colours.deep_deletion", "value": "#FF0000"}]
    s, fake_s = rr.amp6_session(
        single_dir,
        [
            tool_response([rr.rerun(settings=[rr.setting("gene.amp_ploidy_factor", 3.5)])]),
            done,
            tool_response([ev]),
            done,
            tool_response([draw(run="x1", figure="fig1", style=style)]),
            done,
            tool_response([draw(zoom="chr8")]),
            done,
        ],
    )
    c, fake_c = cr.compare_session_with_profiles(
        cmp_dir,
        [
            tool_response([cr.rerun(tumour="B", settings=cr.GAIN_15)]),
            done,
            tool_response([draw(run="x1", figure="fig2")]),
            done,
            tool_response([draw()]),
            done,
        ],
        a=barcode,
        b="met",
    )
    assert any(
        seg.start == SPLIT_START
        for seg in s.profile.segments  # type: ignore[union-attr]
    )
    for q in ("Re-run", "Why?", "Draw the re-run", "Show chromosome 8"):
        s.ask(q)
    for q in ("Re-run B", "Draw the re-run", "Draw it"):
        c.ask(q)
    # The calls really ran: the folders exist and no tool result was refused.
    assert (single_dir / "data" / "chat" / session_id / "runs" / "x1").is_dir()
    assert (single_dir / "data" / "chat" / session_id / "figures").is_dir()
    assert (cmp_dir / "data" / "chat" / session_id / "runs" / "x1").is_dir()
    assert (cmp_dir / "data" / "chat" / session_id / "figures").is_dir()
    for fake, n in ((fake_s, 4), (fake_c, 3)):
        returned = [
            b
            for r in fake.requests
            if isinstance(r.messages[-1]["content"], list)
            for b in r.messages[-1]["content"]
            if b.get("type") == "tool_result"
        ]
        assert len(returned) == n and all(b.get("is_error") is not True for b in returned)
        rerun_out = json.loads(returned[0]["content"])  # the first call is the re-run
        assert rerun_out["run"] == "x1" and rerun_out["settings"]
        assert all(v.startswith("{x1:") for v in rerun_out["settings"].values())
    assert barcode in Path(cmp_dir / "cmp" / "comparison.json").read_text()  # present locally

    forbidden = [
        "CANARY-RR-1",
        "CANARY-CMP-A",
        "CANARY-CMP-B",
        barcode,
        "TCGA-AB",
        "runs/",
        "figures/",
        "index.html",
        str(SPLIT_START),
        f"{SPLIT_START:,}",
        *_path_forms(tmp_path),
        str(single_dir),
        str(cmp_dir),
    ]
    for fake in (fake_s, fake_c):
        blob = _blob(fake)
        for value in forbidden:
            assert value not in blob, value
        assert re.search(r"sess", blob) is None
        assert re.search(r"[\/]chat[\/]", blob) is None
