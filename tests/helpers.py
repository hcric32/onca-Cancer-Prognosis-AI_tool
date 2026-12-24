"""Synthetic tumour profiles for tests. No real patient data."""

from __future__ import annotations

import functools
import json
from pathlib import Path

import pytest

from onca import validation_status as vs
from onca.evidence.model import EvidenceBundle
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.known_biology import CheckOutcome
from onca.models import CopyNumberSegment, TumourProfile

SegmentSpec = tuple[str, int, int, float, float | None, float | None]


def make_profile(
    specs: list[SegmentSpec],
    build: GenomeBuild = GenomeBuild.GRCH38,
    purity: float | None = None,
    ploidy: float | None = None,
    label: str = "synthetic",
) -> TumourProfile:
    segments = tuple(
        CopyNumberSegment(chromosome=c, start=s, end=e, total_cn=t, major_cn=ma, minor_cn=mi)
        for c, s, e, t, ma, mi in specs
    )
    return TumourProfile(
        sample_label=label,
        build=build,
        source_format="synthetic",
        segments=segments,
        input_sha256="0" * 64,
        purity=purity,
        ploidy=ploidy,
    )


def uniform_profile(
    major: float, minor: float, build: GenomeBuild = GenomeBuild.GRCH38
) -> TumourProfile:
    """Every autosome as one segment with the given allele-specific copy number."""
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(build, c), major + minor, major, minor) for c in AUTOSOMES
    ]
    return make_profile(specs, build=build)


def busy_profile(build: GenomeBuild = GenomeBuild.GRCH38) -> TumourProfile:
    """A profile with many copy-number events (≥20 non-diploid segments), deterministic."""
    specs: list[SegmentSpec] = []
    cn_cycle = [(1.0, 1.0), (2.0, 1.0), (1.0, 0.0), (3.0, 1.0), (2.0, 2.0), (1.0, 1.0)]
    for c in AUTOSOMES:
        length = chromosome_length(build, c)
        step = length // 6
        for i, (ma, mi) in enumerate(cn_cycle):
            start = i * step + 1
            end = length if i == 5 else (i + 1) * step
            specs.append((c, start, end, ma + mi, ma, mi))
    return make_profile(specs, build=build)


ERBB2_FAILED = "ERBB2 amplification frequency in BRCA (BRCA)"


def check_outcome(**fields: object) -> CheckOutcome:
    """A known-biology outcome with placeholder figures; `fields` override them."""
    base: dict[str, object] = {
        "id": "test_check",
        "output": "gene_cn",
        "statement": "test statement",
        "status": "passed",
        "observed": "15%",
        "expected": "10% to 20%",
        "statistic": "frequency",
        "n": 1000,
        "run_date": "2026-11-03",
        "onca_version": "0.0.0",
    }
    return CheckOutcome.model_validate({**base, **fields})


def patch_known_biology(
    monkeypatch: pytest.MonkeyPatch, outcomes: dict[str, list[CheckOutcome]]
) -> None:
    """Replace the loaded validation status with one carrying `outcomes` per status key; a key
    with a failed outcome is not validated (the strict rule). Keys not in `outcomes` carry no
    outcomes, so tests do not depend on the shipped results."""
    status = {
        k: e.model_copy(update={"known_biology": []})
        for k, e in vs.load_validation_status().items()
    }
    for key, outs in outcomes.items():
        entry = status[key]
        failed = any(o.status == "failed" for o in outs)
        status[key] = entry.model_copy(
            update={"known_biology": outs, "validated": entry.validated and not failed}
        )
    monkeypatch.setattr(vs, "load_validation_status", lambda: status)


def patch_erbb2_failure(monkeypatch: pytest.MonkeyPatch) -> None:
    """gene_cn: one failed ERBB2 check (BRCA) and one passed; aneuploidy: one passed check."""
    patch_known_biology(
        monkeypatch,
        {
            "gene_cn": [
                check_outcome(
                    id="erbb2_amp_brca",
                    statement="ERBB2 amplification frequency in BRCA",
                    gene="ERBB2",
                    cancer_type="BRCA",
                    status="failed",
                    observed="2%",
                ),
                check_outcome(
                    id="myc_amp_ov",
                    statement="MYC amplification frequency in OV",
                    gene="MYC",
                    cancer_type="OV",
                ),
            ],
            "aneuploidy": [
                check_outcome(
                    id="arm_8q_gain",
                    output="aneuploidy",
                    statement="8q gain is common across cancers",
                    arm="8q",
                )
            ],
        },
    )


# Keys that were not validated until the independent-reference checks passed on 2026-11-10.
NOT_VALIDATED_BEFORE_2026_11_10 = (
    "wgii",
    "ploidy.fraction_genome_altered",
    "wgd.fraction_major_cn_ge_2",
)


def patch_unvalidated(monkeypatch: pytest.MonkeyPatch, *keys: str) -> None:
    """Mark the given status keys not validated, so tests that need an unvalidated method do
    not depend on the shipped status."""
    status = dict(vs.load_validation_status())
    for key in keys:
        status[key] = status[key].model_copy(update={"validated": False})
    monkeypatch.setattr(vs, "load_validation_status", lambda: status)


def patch_validated(monkeypatch: pytest.MonkeyPatch, *keys: str) -> None:
    """Mark the given status keys validated (mirror of ``patch_unvalidated``), so tests that
    need a validated method do not depend on the shipped status."""
    status = dict(vs.load_validation_status())
    for key in keys:
        status[key] = status[key].model_copy(update={"validated": True})
    monkeypatch.setattr(vs, "load_validation_status", lambda: status)


@functools.cache
def any_bundle() -> EvidenceBundle:
    """A real evidence bundle (busy profile, no sensitivity runs) for rendering tests whose
    results come from elsewhere; built once per session. Do not mutate it."""
    from onca.evidence.build import run_analysis_with_evidence
    from onca.tools.registry import default_tools

    _, bundle = run_analysis_with_evidence(busy_profile(), default_tools(), sensitivity=False)
    assert bundle is not None
    return bundle


def drop_checksums(evidence_dir: Path) -> None:
    """The manifest as Onca wrote it before file checksums were recorded, so that a test can
    hand-edit a table or findings.json and still have the bundle accepted."""
    path = evidence_dir / "manifest.json"
    manifest = json.loads(path.read_text(encoding="utf-8"))
    manifest.pop("findings_sha256")
    for info in manifest["tables"].values():
        info.pop("sha256")
    path.write_text(json.dumps(manifest), encoding="utf-8")
