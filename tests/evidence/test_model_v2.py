from onca.evidence.model import BaselineRange, Finding, FlipPoint, Manifest, make_finding


def test_baseline_range_text() -> None:
    r = BaselineRange(baseline=2, low=1.5, high=2.5, low_inclusive=True, high_inclusive=True)
    assert r.text() == "1.50–2.50"  # noqa: RUF001


def test_fraction_display_tiny_nonzero() -> None:
    f = make_finding(kind="fraction", value=0.000058, id="homdel_fraction", title="x", tool="loh")
    assert f.display == "<0.01%"
    g = make_finding(kind="fraction", value=0.004, id="x", title="x", tool="loh")
    assert g.display == "<1%"
    z = make_finding(kind="fraction", value=0.0, id="x", title="x", tool="loh")
    assert z.display == "0%"
    ok = make_finding(kind="fraction", value=0.25, id="x", title="x", tool="loh")
    assert ok.display == "25%"


def test_new_finding_fields_default() -> None:
    f = Finding(id="x", title="x", tool="t")
    assert f.flip_point is None and f.baseline_range is None
    assert f.validation.method == "not_validated" and f.validation.input == "computed"
    assert f.validation.biology_passed == 0 and f.validation.biology_total == 0
    assert f.sensitivity.not_informative == []


def test_flip_point_defaults_and_manifest_version() -> None:
    assert FlipPoint().above is None and FlipPoint().below_call is None
    m = Manifest(onca_version="x", created_at="t", tables={}, sensitivity_grid=[])
    assert m.schema_version == "2"
