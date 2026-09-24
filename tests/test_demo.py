"""Test the demo tumour selection."""

from __future__ import annotations

import pandas as pd
import pytest

from onca.demo import pick_demo_case
from onca.errors import InputError


def test_pick_is_deterministic_and_prefers_wgd_brca() -> None:
    summary = pd.DataFrame(
        {
            "name": ["TCGA-Z", "TCGA-B", "TCGA-A", "TCGA-C"],
            "cancer_type": ["BRCA", "BRCA", "OV", "BRCA"],
            "QC": ["Pass", "Pass", "Pass", "Likely normal"],
            "WGD": [1, 1, 1, 1],
        }
    )
    assert pick_demo_case(summary) == "TCGA-B"


def test_pick_handles_wgd_as_string() -> None:
    """WGD column may be read as strings when it contains '1+' values."""
    summary = pd.DataFrame(
        {
            "name": ["TCGA-Z", "TCGA-B", "TCGA-A", "TCGA-C"],
            "cancer_type": ["BRCA", "BRCA", "OV", "BRCA"],
            "QC": ["Pass", "Pass", "Pass", "Likely normal"],
            "WGD": ["1+", "1", "0", "1"],  # String values, not ints
        }
    )
    assert pick_demo_case(summary) == "TCGA-B"


def test_pick_raises_clear_error_when_no_case_qualifies() -> None:
    summary = pd.DataFrame(
        {
            "name": ["TCGA-A", "TCGA-B"],
            "cancer_type": ["OV", "BRCA"],
            "QC": ["Pass", "Likely normal"],
            "WGD": [1, 1],
        }
    )
    with pytest.raises(InputError, match="demo"):
        pick_demo_case(summary)
