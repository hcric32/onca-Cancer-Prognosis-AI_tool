"""`onca compare` relies on tool versions to tell findings made under different rules apart, so a
tool whose output changes must raise its version (TST-03)."""

from __future__ import annotations

import hashlib
import json
from typing import Any

import pytest

from onca.annotation import panel_version
from onca.genome import GenomeBuild, chromosome_length
from onca.models import TumourProfile
from onca.tools.base import ToolStatus, execute_tool_with_evidence
from onca.tools.registry import default_tools
from tests.compare.helpers import base_specs
from tests.helpers import SegmentSpec, busy_profile, make_profile

# tool -> (version, digest of what it returns for `_profiles`). When a digest changes because a
# rule changed, raise the tool's `version` and record both. When only the gene panel changed,
# its own version tells the results apart: record the new digest.
RECORDED = {
    "ploidy": ("1.0.0", "63a87de94ba707b5"),
    "wgd": ("1.0.0", "353cb2a8923c69ad"),
    "aneuploidy": ("1.0.0", "c61bfeeffe8cc23e"),
    "gene_cn": ("1.0.0", "90d041303eeb83b9"),
    "loh": ("1.0.0", "f8bc1044d9e2a3fd"),
    "wgii": ("1.0.0", "34e669f2a7e94a31"),
}  # cin_signatures runs an R package, which records its own version
RECORDED_PANEL = "v1.1"


def _gapped() -> TumourProfile:
    """Fractional copy numbers, amplified pieces either side of short and long unmeasured gaps
    and of a centromere, a deep deletion, and an arm covered in part."""
    n = chromosome_length(GenomeBuild.GRCH38, "8")
    specs: list[SegmentSpec] = [s for s in base_specs() if s[0] not in ("8", "13")]
    specs += [
        ("8", 1, 40_000_000, 2.4, 1.4, 1.0),
        ("8", 40_000_001, 43_000_000, 9.0, 8.0, 1.0),
        ("8", 47_000_000, 60_000_000, 9.0, 8.0, 1.0),
        ("8", 60_050_000, 70_000_000, 9.5, 8.5, 1.0),
        ("8", 75_000_000, 80_000_000, 9.0, 8.0, 1.0),
        ("8", 80_000_001, n, 2.6, 1.6, 1.0),
        ("13", 40_000_000, 48_000_000, 1.0, 1.0, 0.0),
        ("13", 48_000_001, 49_000_000, 0.2, 0.2, 0.0),
    ]
    return make_profile(specs)


def _plain(x: Any) -> Any:
    if isinstance(x, float):
        return round(x, 6)
    if isinstance(x, dict):
        return {str(k): _plain(v) for k, v in x.items()}
    if isinstance(x, list | tuple):
        return [_plain(v) for v in x]
    return x


def _digests() -> dict[str, tuple[str, str]]:
    """Calls, values and table rows only: wording may change without a new version."""
    out: dict[str, tuple[str, str]] = {}
    for tool in default_tools():
        if tool.name == "cin_signatures":
            continue
        seen: list[Any] = []
        for profile in (busy_profile(), make_profile(base_specs()), _gapped()):
            result, evidence = execute_tool_with_evidence(tool, profile)
            assert result.status is ToolStatus.OK, result.reason
            seen.append(result.data)
            if evidence is not None:
                seen.append([(f.id, f.call, f.value, f.margin) for f in evidence.findings])
                seen.append([evidence.arms, evidence.genes, evidence.regions])
        text = json.dumps(_plain(seen), sort_keys=True)
        out[tool.name] = (tool.version, hashlib.sha256(text.encode()).hexdigest()[:16])
    return out


@pytest.fixture(scope="module")
def digests() -> dict[str, tuple[str, str]]:
    return _digests()


@pytest.mark.parametrize("name", sorted(RECORDED))
def test_a_changed_tool_output_needs_a_new_version(
    name: str, digests: dict[str, tuple[str, str]]
) -> None:
    assert set(digests) == set(RECORDED)
    assert digests[name] == RECORDED[name], (
        f"{name} now returns something else for the same input. If a rule changed, raise its "
        "version, then record the new version and digest here."
    )


def test_the_recorded_gene_panel_is_the_one_in_use() -> None:
    assert panel_version() == RECORDED_PANEL
