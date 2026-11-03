import pandas as pd

from scripts.validation.cin_unrounded_activities import cancer_types_by_case, to_long


def test_cancer_types_keyed_on_twelve_character_barcode() -> None:
    summary = pd.DataFrame(
        {"name": ["TCGA-02-0001", "TCGA-02-0003-01A"], "cancer_type": ["GBM", "LGG"]}
    )
    assert cancer_types_by_case(summary) == {"TCGA-02-0001": "GBM", "TCGA-02-0003": "LGG"}


def test_to_long_joins_cancer_type_and_drops_unknown_cases() -> None:
    acts = {
        "TCGA-02-0001": {"CX1": 0.5, "CX2": 1.5},
        "TCGA-02-0003-01A": {"CX1": 2.0},
        "TCGA-99-9999": {"CX1": 9.0},
    }
    long = to_long(acts, {"TCGA-02-0001": "GBM", "TCGA-02-0003": "LGG"})
    assert list(long.columns) == ["case", "cancer_type", "feature", "value"]
    assert sorted(long["case"].unique()) == ["TCGA-02-0001", "TCGA-02-0003"]
    row = long[(long["case"] == "TCGA-02-0003") & (long["feature"] == "cin_signatures.CX1")]
    assert row["cancer_type"].item() == "LGG" and row["value"].item() == 2.0
    assert len(long) == 3
