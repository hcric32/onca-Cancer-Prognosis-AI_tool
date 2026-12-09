"""Figure 9: histogram of each SNV's cancer-cell fraction."""

from __future__ import annotations

import json
from pathlib import Path

from onca.figures import charts as C
from onca.figures import data as D
from onca.figures import render
from onca.figures.options import resolve_options
from onca.subclonal_display import HISTOGRAM_CAPTION
from tests.figures.helpers import written
from tests.helpers import busy_profile
from tests.test_subclonal_display import _ev

OPTS = resolve_options({}, {})


def _tables(**kw: object) -> D.FigureTables:
    t = D.FigureTables.__new__(D.FigureTables)
    values = {
        "chromosomes": OPTS["fig.chromosomes"],
        "header": {"sample": "s", "build": "hg38", "onca_version": "0", "custom": ""},
        "subclonal": _ev("yes"),
    }
    for k, v in (values | kw).items():
        object.__setattr__(t, k, v)
    return t


def test_fig9_has_rule_and_caption() -> None:
    spec = C.snv_histogram_chart(_tables(), OPTS).to_dict()
    text = json.dumps(spec)
    assert HISTOGRAM_CAPTION in text
    layers = spec["layer"]
    assert any(layer["mark"]["type"] == "rule" for layer in layers)
    assert '"value": 0.9' in text or '"ccf": 0.9' in text
    assert '"step": 0.05' in text


def test_fig9_only_when_snvs_were_fitted(tmp_path: Path) -> None:
    path = written(tmp_path, busy_profile(), cancer_type="BRCA")
    t = D.figure_tables(D.load_figure_input(path), OPTS)
    assert t.subclonal is None and "fig9" not in render.build_charts(t, OPTS)
    t2 = D.FigureTables(**{**t.__dict__, "subclonal": _ev("yes")})
    assert "fig9" in render.build_charts(t2, OPTS)
    t3 = D.FigureTables(**{**t.__dict__, "subclonal": _ev("not_enough_data", snv_ccfs=[])})
    assert "fig9" not in render.build_charts(t3, OPTS)
