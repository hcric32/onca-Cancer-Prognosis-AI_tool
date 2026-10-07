import ast
from pathlib import Path

import pytest

from onca.precision import DECIMALS, basis, display


@pytest.mark.parametrize(
    ("kind", "value", "shown"),
    [
        ("ploidy", 2.58737, "2.59"),
        ("copy_number", 4.0, "4.00"),
        ("fraction", 0.5123, "51%"),
        ("purity", 0.77, "77%"),
        ("purity", 0.7712, "77.12%"),
        ("wgii", 0.5212, "0.52"),
        ("activity", 0.5361, "0.54"),
        ("count", 18, "18"),
        ("bp", 1234567, "1,234,567 bp"),
        ("megabases", 2_340_000, "2.3 Mb"),
        ("coordinate", 69212001, "69,212,001"),
        ("flag", True, "yes"),
        ("flag", False, "no"),
        ("text", "loss", "loss"),
    ],
)
def test_display(kind: str, value: object, shown: str) -> None:
    assert display(kind, value) == shown  # type: ignore[arg-type]


def test_none_is_not_available() -> None:
    assert display("ploidy", None) == "not available"


def test_every_kind_has_basis() -> None:
    for kind in DECIMALS:
        assert basis(kind)


def test_no_module_formats_numbers_on_its_own() -> None:
    """Tools and summaries must not use f-string format specs (":.2f", ":.0%", ":g", ...):
    every displayed number goes through onca.precision.display."""
    root = Path("src/onca")
    offenders = []
    for path in [*root.joinpath("tools").glob("*.py"), root / "agent" / "summaries.py"]:
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.FormattedValue) and node.format_spec is not None:
                offenders.append(f"{path}:{node.lineno}")
    assert offenders == []


def test_summary_display_changes_approved_2026_10_07() -> None:
    """Display change 1: gene CN 1 -> 2 decimals; change 2: purity keeps supplied decimals."""
    from onca.agent.summaries import _tool_values, format_scalar

    genes = {"genes": {"MYC": {"state": "amplification", "copy_number": 6.04}}}
    assert ("gene_cn.genes.MYC.copy_number", "6.04") in _tool_values("gene_cn", genes)
    assert format_scalar("purity", 0.7712) == "77.12%"
    assert format_scalar("purity", 0.77) == "77%"
