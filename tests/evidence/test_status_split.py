"""Report truthfulness task 2: a finding's status is three parts (method, biology checks, input).
The old ``validated`` flag is unchanged."""

from __future__ import annotations

import functools
import json
from pathlib import Path

import pytest

from onca import validation_status as vs
from onca.annotation import gene_panel
from onca.evidence.build import run_analysis_with_evidence
from onca.evidence.explain import format_finding, status_text
from onca.evidence.model import EvidenceBundle, Finding
from onca.genome import GenomeBuild
from onca.tools.registry import default_tools
from tests.helpers import busy_profile, check_outcome, make_profile, patch_known_biology
from tests.test_cin_signatures import FakeBackend

# Findings of the fixture bundle (tests/helpers.busy_profile) whose old flag is True, captured
# from the branch head before finalise_findings was changed; every other finding is False.
VALIDATED_IDS = {
    "aneuploidy_score",
    "fga",
    "homdel_fraction",
    "loh_fraction",
    "ploidy",
    "wgd",
    "wgii",
    *(
        f"arm:{n}{a}"
        for n in range(1, 23)
        for a in "pq"
        if f"{n}{a}" not in {"13p", "14p", "15p", "21p", "22p"}
    ),
}
# With the stand-in CIN back-end, so the count is the same with and without the R package.
TOTAL_FINDINGS = 695
ARM_LABELS = (
    "calculated correctly: not recorded; independent evidence: agrees (Taylor 2018 (from ABSOLUTE))"
)


def _bundle(profile, params=None):  # type: ignore[no-untyped-def]
    return run_analysis_with_evidence(
        profile, default_tools(FakeBackend()), params=params, sensitivity=False
    )[1]


def by_id(bundle: EvidenceBundle, finding_id: str) -> Finding:
    return next(f for f in bundle.findings if f.id == finding_id)


def _gene(sym: str):  # type: ignore[no-untyped-def]
    return next(g for g in gene_panel(GenomeBuild.GRCH38) if g.gene == sym)


def _profile(**kwargs):  # type: ignore[no-untyped-def]
    """CCND1 amplified on 11; all of chromosome 2 gained to 3 copies."""
    g = _gene("CCND1")
    return make_profile(
        [
            ("11", 1, g.start - 1000, 2.0, 1.0, 1.0),
            ("11", g.start - 999, g.end + 1000, 9.0, 8.0, 1.0),
            ("11", g.end + 1001, 135_000_000, 2.0, 1.0, 1.0),
            ("2", 1, 240_000_000, 3.0, 2.0, 1.0),
            ("3", 1, 190_000_000, 2.0, 1.0, 1.0),
        ],
        **kwargs,
    )


@functools.cache
def _plain() -> EvidenceBundle:
    return _bundle(_profile())


def test_old_flag_unchanged_on_fixture_bundle() -> None:
    flags = {f.id: f.validation.validated for f in _bundle(busy_profile()).findings}
    assert len(flags) == TOTAL_FINDINGS
    assert {k for k, v in flags.items() if v} == VALIDATED_IDS


def test_supplied_purity_status() -> None:
    f = by_id(_bundle(_profile(purity=0.6)), "purity")
    assert f.validation.input == "supplied" and f.validation.method == "not_applicable"
    assert status_text(f) == "supplied by you"


def test_supplied_ploidy_status() -> None:
    b = _bundle(_profile(purity=0.6, ploidy=2.1))
    assert by_id(b, "ploidy").validation.input == "supplied"
    assert by_id(_plain(), "ploidy").validation.input == "computed"
    assert by_id(b, "fga").validation.input == "computed"


def test_gene_amplification_validated_gain_not() -> None:
    b = _plain()
    amp = by_id(b, "gene:CCND1")
    assert amp.call == "amplification" and amp.validation.method == "validated"
    gained = next(f for f in b.findings if f.id.startswith("gene:") and f.call == "gain")
    assert gained.validation.method == "not_validated"
    assert gained.validation.method_reason == "gene gain calls are not validated"
    assert status_text(gained).startswith(
        "calculated correctly: not recorded; independent evidence: not tested"
    )


def test_failed_check_goes_to_biology_not_method(monkeypatch: pytest.MonkeyPatch) -> None:
    # A failed check recorded on a validated key, with the key's own flag left as it was: the
    # strict loader would also unset the flag, so the state is set up by hand.
    status = dict(vs.load_validation_status())
    failed = check_outcome(
        id="arm_11q", output="aneuploidy", statement="11q check", arm="11q", status="failed"
    )
    status["aneuploidy"] = status["aneuploidy"].model_copy(update={"known_biology": [failed]})
    monkeypatch.setattr(vs, "load_validation_status", lambda: status)
    f = by_id(_bundle(_profile()), "arm:11q")
    assert f.validation.method == "validated" and f.validation.validated is False
    assert (f.validation.biology_passed, f.validation.biology_total) == (0, 1)
    assert "biology checks failed:" in status_text(f)
    assert status_text(f).startswith(ARM_LABELS)


def test_biology_counts_shown_when_all_passed(monkeypatch: pytest.MonkeyPatch) -> None:
    patch_known_biology(
        monkeypatch, {"aneuploidy": [check_outcome(id="a", output="aneuploidy", arm="11q")]}
    )
    b = _bundle(_profile())
    f = by_id(b, "arm:11q")
    assert (f.validation.biology_passed, f.validation.biology_total) == (1, 1)
    assert status_text(f).endswith("biology checks 1 of 1 passed")
    other = by_id(b, "arm:3p")  # the check is scoped to 11q
    assert other.validation.biology_total == 0 and "biology" not in status_text(other)


def test_custom_settings_reason() -> None:
    f = by_id(_bundle(_profile(), params={"ploidy": {"x": 1.0}}), "ploidy")
    assert f.validation.method == "not_validated"
    assert f.validation.method_reason == "custom settings"
    assert "custom settings" in status_text(f)


def test_sex_chromosome_region_reason() -> None:
    g = _gene("AR")
    prof = make_profile(
        [("X", g.start - 1000, g.end + 1000, 9.0, 8.0, 1.0), ("2", 1, 240_000_000, 2.0, 1.0, 1.0)]
    )
    regions = [f for f in _bundle(prof).findings if f.id.startswith("region:")]
    assert regions
    assert all(f.validation.method_reason == "not validated on chrX/Y" for f in regions)


def _real_loader_state(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, key: str, **outcome: object
) -> None:
    """The shipped status with one failed known-biology check added to ``key``, loaded by the
    real loader (which refuses ``validated`` with a failed check, so the entry is recorded
    not validated, as it would be in a real status file)."""
    raw = json.loads(
        (Path(vs.__file__).parent / "data" / "validation_status.json").read_text(encoding="utf-8")
    )
    raw[key]["known_biology"] = [check_outcome(status="failed", **outcome).model_dump()]
    raw[key]["validated"] = False
    p = tmp_path / "status.json"
    p.write_text(json.dumps(raw), encoding="utf-8")
    status = vs._load(p)
    assert not status[key].validated
    monkeypatch.setattr(vs, "load_validation_status", lambda: status)


def test_real_loader_failed_tool_check_is_biology_not_method(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    _real_loader_state(
        monkeypatch,
        tmp_path,
        "aneuploidy",
        id="x",
        output="aneuploidy",
        arm="11q",
        statement="11q check",
    )
    f = by_id(_bundle(_profile()), "arm:11q")
    assert f.validation.validated is False
    assert f.validation.method == "validated" and f.validation.method_reason is None
    assert (f.validation.biology_passed, f.validation.biology_total) == (0, 1)
    assert status_text(f).startswith(f"{ARM_LABELS} · biology checks failed: 11q check")


def test_real_loader_failed_gene_cn_check_is_biology_not_method(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    _real_loader_state(
        monkeypatch, tmp_path, "gene_cn", id="y", gene="CCND1", statement="CCND1 check"
    )
    b = _bundle(_profile())
    amp = by_id(b, "gene:CCND1")
    assert amp.validation.validated is False
    assert amp.validation.method == "validated" and amp.validation.method_reason is None
    assert "biology checks failed: CCND1 check" in status_text(amp)
    gained = next(f for f in b.findings if f.id.startswith("gene:") and f.call == "gain")
    assert gained.validation.method_reason == "gene gain calls are not validated"


def test_format_finding_shows_three_part_status() -> None:
    b = _plain()
    f = by_id(b, "gene:CCND1")
    assert status_text(f) in format_finding(f, b).splitlines()[0]
