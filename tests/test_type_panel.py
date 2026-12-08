import json
from pathlib import Path

import pytest

from onca import type_panel
from onca.type_panel import (
    MEASURE_NAMES,
    MEASURE_STATUS_KEY,
    MEASURES,
    PanelFile,
    arm_state,
    load_type_panel,
    percentile_with_range,
    share_with_range,
)

FIXTURE = Path(__file__).parent / "data" / "type_panel_small.json"


def test_percentile_matches_reference_store_formula():
    pct, lo, hi = percentile_with_range([0.1, 0.2, 0.3, 0.4], 0.3)
    assert pct == 62.5 and lo < 62.5 < hi


def test_percentile_at_extremes_and_ties():
    v = [0, 0, 0, 0, 1, 2]
    for x in (0, -1, 2, 5):
        pct, lo, hi = percentile_with_range(v, x)
        assert 0 <= lo <= pct <= hi <= 100


def test_zero_variance_gives_none():
    assert percentile_with_range([0.0, 0.0, 0.0], 0.0) is None
    assert percentile_with_range([], 1.0) is None


def test_range_narrows_with_n():
    small = percentile_with_range(list(range(12)), 9.5)
    big = percentile_with_range(list(range(1200)), 950)
    assert (small[2] - small[1]) > (big[2] - big[1])


def test_share_with_range():
    share, lo, hi = share_with_range(1, 4)
    assert share == 25.0 and 0 <= lo < 25.0 < hi <= 100
    assert share_with_range(0, 5)[1] == 0.0
    assert share_with_range(5, 5)[2] == 100.0


def test_arm_state():
    assert arm_state(None, 2) is None
    assert arm_state(2.5, 2) == 1
    assert arm_state(1.5, 2) == -1
    assert arm_state(2.49, 2) == 0
    assert arm_state(3.4, 4) == -1


def test_measure_tables_agree():
    assert set(MEASURE_NAMES) == set(MEASURES) == set(MEASURE_STATUS_KEY)
    assert MEASURE_STATUS_KEY["regions.amplification_count"] == "gene_cn.regions.amplification"


def test_fixture_loads_via_model():
    panel = PanelFile.model_validate(json.loads(FIXTURE.read_text()))
    assert set(panel.types) == {"AAA", "BBB"} and panel.types["AAA"].arms["1p"].loss == 2


def test_loader_reads_packaged_text_and_caches(monkeypatch):
    monkeypatch.setattr(type_panel, "_read_packaged", FIXTURE.read_text)
    load_type_panel.cache_clear()
    try:
        assert load_type_panel().version == "test-1"
        assert load_type_panel() is load_type_panel()
    finally:
        load_type_panel.cache_clear()


def test_loader_rejects_unsorted(monkeypatch):
    data = json.loads(FIXTURE.read_text())
    data["types"]["AAA"]["measures"]["aneuploidy.score"] = [3, 1, 2]
    monkeypatch.setattr(type_panel, "_read_packaged", lambda: json.dumps(data))
    load_type_panel.cache_clear()
    try:
        with pytest.raises(ValueError, match="not sorted"):
            load_type_panel()
    finally:
        load_type_panel.cache_clear()


@pytest.mark.skip(reason="built in Task 2")
def test_packaged_file_loads():
    p = load_type_panel()
    assert "BRCA" in p.types and p.version
