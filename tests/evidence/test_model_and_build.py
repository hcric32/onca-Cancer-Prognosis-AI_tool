import pytest

from onca.analysis import run_analysis
from onca.evidence.build import rebuild_evidence, run_analysis_with_evidence
from onca.evidence.bundle import EvidenceError
from onca.evidence.model import COLUMNS, make_finding
from onca.evidence.segments import segment_id, segments_table
from onca.results import results_json_schema
from onca.tools.registry import default_tools
from tests.helpers import busy_profile, make_profile
from tests.test_cin_signatures import FakeBackend


def _both():  # type: ignore[no-untyped-def]
    return run_analysis_with_evidence(
        busy_profile(),
        default_tools(FakeBackend()),
        cancer_type="BRCA",
        created_at="2026-10-07T00:00:00+00:00",
        sensitivity=False,
    )


def _comparable(r):  # type: ignore[no-untyped-def]
    d = r.model_dump(mode="json")
    for tr in d["tool_results"].values():
        tr["provenance"].pop("runtime_seconds")  # wall-clock time differs between runs
    return d


def test_results_unchanged_by_evidence_path() -> None:
    results, _ = _both()
    plain = run_analysis(
        busy_profile(),
        default_tools(FakeBackend()),
        cancer_type="BRCA",
        created_at="2026-10-07T00:00:00+00:00",
    )
    assert _comparable(results) == _comparable(plain)
    # As a key: the word itself appears in summaries ("shows no evidence of ...").
    assert '"evidence":' not in results.model_dump_json()
    assert '"evidence"' not in results_json_schema()


def test_rebuild_refuses_segments_that_do_not_reproduce_the_stored_results() -> None:
    # Same tumour but for one segment, 2 copies in the results and 6 in the file supplied.
    def profile(cn: float):  # type: ignore[no-untyped-def]
        return make_profile(
            [("1", 1, 200_000_000, 2.0, 1.0, 1.0), ("8", 1, 100_000_000, cn, cn - 1, 1.0)]
        )

    tools = default_tools(FakeBackend())
    results = run_analysis(profile(2.0), tools)
    assert rebuild_evidence(results, profile(2.0), tools).findings
    with pytest.raises(EvidenceError, match="different Onca version or settings") as err:
        rebuild_evidence(results, profile(6.0), tools)
    assert err.value.kind == "mismatch"


def test_segments_table_full_precision_and_states() -> None:
    prof = make_profile(
        [
            ("1", 1, 1000, 2.7, 2.0, 0.7),
            ("1", 1001, 2000, 1.0, 1.0, 0.0),
            ("2", 1, 1000, 2.0, None, None),
        ]
    )
    rows = segments_table(prof, baseline=2, ploidy=2.0)
    assert [r["segment_id"] for r in rows] == [segment_id(0), segment_id(1), segment_id(2)]
    assert rows[0]["total_cn"] == 2.7 and rows[0]["state"] == "gain"
    assert rows[1]["state"] == "loss" and rows[1]["loh"] is True
    assert rows[2]["loh"] is None and rows[2]["major_cn"] is None
    assert set(rows[0]) == set(COLUMNS["segments"])


def test_every_tool_result_has_findings_with_status() -> None:
    results, bundle = _both()
    tools_with_findings = {f.tool for f in bundle.findings}
    assert tools_with_findings >= set(results.tool_results)
    for f in bundle.findings:
        assert f.result_id == results.tool_results[f.tool].result_id
        assert (f.display and f.precision_basis) or f.status != "ok"


def test_data_findings_values_full_precision() -> None:
    from onca.tools.genome_state import ploidy_and_baseline

    results, bundle = _both()
    by_id = {f.id: f for f in bundle.findings}
    full_ploidy = ploidy_and_baseline(busy_profile())[0]
    assert by_id["ploidy"].value == full_ploidy  # not the 4-dp value stored in results.json
    assert round(full_ploidy, 4) == results.tool_results["ploidy"].data["ploidy"]
    assert by_id["fga"].value == pytest.approx(
        results.tool_results["ploidy"].data["fraction_genome_altered"], abs=5e-5
    )
    assert by_id["fga"].display.endswith("%")
    assert any(i.startswith("cin:CX") for i in by_id)


def test_skipped_tool_findings_have_reason_and_no_rows() -> None:
    prof = make_profile([("1", 1, 1000, 2.0, None, None)])
    _, bundle = run_analysis_with_evidence(prof, default_tools(FakeBackend()), sensitivity=False)
    wgd = [f for f in bundle.findings if f.tool == "wgd"]
    assert wgd and all(f.status == "skipped" and f.reason and not f.evidence for f in wgd)


def test_make_finding_fills_precision() -> None:
    f = make_finding(kind="ploidy", value=2.58737, id="ploidy", title="Ploidy", tool="ploidy")
    assert f.display == "2.59" and f.display_precision == "2 decimals" and f.precision_basis


def test_tool_evidence_returned_but_never_serialised() -> None:
    from onca.evidence.model import ToolEvidence
    from onca.models import InputField
    from onca.tools.base import ToolOutput, execute_tool, execute_tool_with_evidence

    ev = ToolEvidence(findings=[make_finding(kind="count", value=3, id="x", title="X", tool="t")])

    class T:
        name, title, version, citation = "t", "T", "1", "c"
        requires = frozenset({InputField.ABSOLUTE_CN})

        def run(self, profile, params):  # type: ignore[no-untyped-def]
            return ToolOutput(data={}, summary="s", evidence=ev)

    prof = busy_profile()
    result, got = execute_tool_with_evidence(T(), prof, {})
    assert got is ev
    assert "evidence" not in ToolOutput(data={}, summary="s", evidence=ev).model_dump()
    assert execute_tool(T(), prof, {}).result_id == result.result_id


def test_custom_params_note_on_findings() -> None:
    _, bundle = run_analysis_with_evidence(
        busy_profile(),
        default_tools(FakeBackend()),
        params={"ploidy": {"x": 1.0}},
        sensitivity=False,
    )
    ploidy = next(f for f in bundle.findings if f.id == "ploidy")
    assert ploidy.validation.note and ploidy.validation.note.startswith("This result used custom")
    assert ploidy.source.params == {"x": 1.0} and not ploidy.validation.validated


def test_custom_note() -> None:
    from onca.evidence.model import custom_note

    assert custom_note("wgd.fraction", 0.5) == ""
    assert custom_note("wgd.fraction", 0.65) == " (custom; standard 50%)"
    assert custom_note("gene.gain_offset", 0.7) == " (custom; standard 0.5)"


def test_run_analysis_skips_evidence_assembly(monkeypatch: pytest.MonkeyPatch) -> None:
    import onca.evidence.build as build

    kwargs = {"cancer_type": "BRCA", "created_at": "2026-10-07T00:00:00+00:00"}
    expected, _ = run_analysis_with_evidence(
        busy_profile(), default_tools(FakeBackend()), sensitivity=False, **kwargs
    )

    def boom(*a, **k):  # type: ignore[no-untyped-def]
        raise AssertionError("segments_table must not be called")

    monkeypatch.setattr(build, "segments_table", boom)
    plain = run_analysis(busy_profile(), default_tools(FakeBackend()), **kwargs)
    assert _comparable(plain) == _comparable(expected)
    _, bundle = run_analysis_with_evidence(
        busy_profile(), default_tools(FakeBackend()), bundle=False, **kwargs
    )
    assert bundle.findings == [] and all(not rows for rows in bundle.tables.values())


def test_finding_derivation_failure_is_contained(monkeypatch: pytest.MonkeyPatch) -> None:
    import onca.evidence.build as build

    real = build.data_findings

    def flaky(r, profile):  # type: ignore[no-untyped-def]
        if r.tool_name == "ploidy":
            raise RuntimeError("boom")
        return real(r, profile)

    monkeypatch.setattr(build, "data_findings", flaky)
    results, bundle = run_analysis_with_evidence(
        busy_profile(), default_tools(FakeBackend()), sensitivity=False
    )
    assert "ploidy" in results.tool_results
    failed = [f for f in bundle.findings if f.tool == "ploidy"]
    assert len(failed) == 1 and failed[0].status == "failed" and not failed[0].evidence
    assert failed[0].reason == "Evidence could not be derived for this tool."
    assert any(f.tool == "wgd" and f.status == "ok" for f in bundle.findings)


def test_cin_ok_finding_points_at_all_segments_and_withheld_has_none() -> None:
    from onca.evidence.findings import data_findings
    from onca.tools.base import ToolResult
    from tests.helpers import busy_profile

    profile = busy_profile()
    result = next(
        r
        for r in run_analysis_with_evidence(profile, default_tools(FakeBackend()))[
            0
        ].tool_results.values()
        if r.tool_name == "cin_signatures"
    )
    assert isinstance(result, ToolResult)
    patched = result.model_copy(update={"data": {**result.data, "withheld": {"CX7": "x"}}})
    by_id = {f.id: f for f in data_findings(patched, profile)}
    ok = by_id["cin:CX1"]
    assert len(ok.evidence) == 1
    assert ok.evidence[0].table == "segments" and ok.evidence[0].filter == "all segments"
    assert by_id["cin:CX7"].status == "withheld" and by_id["cin:CX7"].evidence == []


def test_loh_and_homdel_pointers_name_the_autosomal_rows() -> None:
    # Chromosome 1: LOH on 25 of 100 Mb, nothing deleted. X: all LOH or deleted, never counted.
    specs = [
        ("1", 1, 25_000_000, 1.0, 1.0, 0.0),
        ("1", 25_000_001, 100_000_000, 2.0, 1.0, 1.0),
        ("X", 1, 50_000_000, 1.0, 1.0, 0.0),
        ("X", 50_000_001, 100_000_000, 0.0, 0.0, 0.0),
    ]
    _, bundle = run_analysis_with_evidence(make_profile(specs), default_tools(FakeBackend()))
    by_id = {f.id: f for f in bundle.findings}
    loh, homdel = by_id["loh_fraction"], by_id["homdel_fraction"]
    assert loh.value == pytest.approx(0.25) and homdel.value == 0
    assert loh.evidence[0].filter == "autosomal segments with loh true"
    assert homdel.evidence[0].filter == "autosomal segments with total_cn below 0.5"
