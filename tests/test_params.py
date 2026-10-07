from pathlib import Path

import pytest

from onca import params as P
from onca.tools.aneuploidy import AneuploidyTool
from onca.tools.gene_cn import GeneCnTool
from onca.tools.genome_state import WgdTool
from tests.helpers import busy_profile, uniform_profile


def test_every_param_has_default_inside_its_range() -> None:
    for spec in P.PARAMS.values():
        assert spec.minimum <= spec.default <= spec.maximum, spec.key
        assert spec.units and spec.meaning and spec.source


def test_defaults_match_previous_constants() -> None:
    assert P.PARAMS["arm.altered_fraction"].default == 0.8
    assert P.PARAMS["arm.neutral_fraction"].default == 0.2
    assert P.PARAMS["arm.min_coverage"].default == 0.5
    assert P.PARAMS["arm.gain_offset"].default == 0.5
    assert P.PARAMS["arm.loss_offset"].default == 0.5
    assert P.PARAMS["gene.gain_offset"].default == 0.5
    assert P.PARAMS["gene.loss_offset"].default == 0.5
    assert P.PARAMS["gene.deep_deletion_cn"].default == 0.5
    assert P.PARAMS["gene.amp_ploidy_factor"].default == 2.0
    assert P.PARAMS["wgd.fraction"].default == 0.5
    assert P.PARAMS["wgd.counted_major_cn"].default == 1.5
    assert P.PARAMS["wgd.borderline"].default == 0.05
    assert P.PARAMS["arm.borderline"].default == 0.05
    assert P.PARAMS["gene.borderline"].default == 0.1


def test_tool_module_constants_equal_registry_defaults() -> None:
    from onca.tools import aneuploidy as an
    from onca.tools import gene_cn as gc
    from onca.tools import genome_state as gs

    assert P.PARAMS["wgd.fraction"].default == gs.WGD_THRESHOLD
    assert P.PARAMS["wgd.counted_major_cn"].default == gs.COUNTED_MAJOR_CN
    assert P.PARAMS["wgd.borderline"].default == gs.WGD_BORDERLINE
    assert P.PARAMS["arm.altered_fraction"].default == an.ARM_ALTERED
    assert P.PARAMS["arm.neutral_fraction"].default == an.ARM_NEUTRAL
    assert P.PARAMS["arm.min_coverage"].default == an.ARM_MIN_COVERAGE
    assert P.PARAMS["gene.deep_deletion_cn"].default == gc.DEEP_DELETION_CN
    assert P.PARAMS["gene.amp_ploidy_factor"].default == gc.AMP_PLOIDY_FACTOR


def test_resolve_groups_by_tool_and_keeps_only_overrides() -> None:
    out = P.resolve_user_params({"arm.altered_fraction": 0.7, "wgd.fraction": 0.55})
    assert out == {"aneuploidy": {"arm.altered_fraction": 0.7}, "wgd": {"wgd.fraction": 0.55}}


@pytest.mark.parametrize(
    ("raw", "fragment"),
    [
        ({"arm.nope": 0.7}, "unknown parameter arm.nope"),
        ({"arm.altered_fraction": "high"}, "arm.altered_fraction must be a number"),
        ({"arm.altered_fraction": True}, "arm.altered_fraction must be a number"),
        ({"arm.altered_fraction": 1.5}, "arm.altered_fraction must be between 0.5 and 1"),
        ({"arm.neutral_fraction": 0.5, "arm.altered_fraction": 0.5}, "must be below"),
    ],
)
def test_resolve_refuses_bad_values(raw: dict[str, object], fragment: str) -> None:
    with pytest.raises(P.ParamError) as exc:
        P.resolve_user_params(raw)
    assert any(fragment in p for p in exc.value.problems)


def test_resolve_reports_every_problem_at_once() -> None:
    with pytest.raises(P.ParamError) as exc:
        P.resolve_user_params({"arm.nope": 1, "wgd.fraction": 9})
    assert len(exc.value.problems) == 2


def test_load_params_file_flattens_tables(tmp_path: Path) -> None:
    f = tmp_path / "p.toml"
    f.write_text("[arm]\naltered_fraction = 0.7\n[wgd]\nfraction = 0.55\n", encoding="utf-8")
    assert P.load_params_file(f) == {"arm.altered_fraction": 0.7, "wgd.fraction": 0.55}


def test_load_params_file_reports_bad_toml(tmp_path: Path) -> None:
    f = tmp_path / "p.toml"
    f.write_text("[arm\n", encoding="utf-8")
    with pytest.raises(P.ParamError, match="not valid TOML"):
        P.load_params_file(f)


def test_parse_set() -> None:
    assert P.parse_set(["arm.altered_fraction=0.7", "wgd.fraction=0.55"]) == {
        "arm.altered_fraction": 0.7,
        "wgd.fraction": 0.55,
    }
    with pytest.raises(P.ParamError, match="key=value"):
        P.parse_set(["arm.altered_fraction"])


def test_tools_default_output_unchanged_by_explicit_defaults() -> None:
    prof = busy_profile()
    for tool, key in (
        (AneuploidyTool(), "arm.altered_fraction"),
        (GeneCnTool(), "gene.gain_offset"),
        (WgdTool(), "wgd.fraction"),
    ):
        base = tool.run(prof, {})
        same = tool.run(prof, {key: P.PARAMS[key].default})
        assert base.data == same.data and base.summary == same.summary


def test_custom_wgd_fraction_changes_call() -> None:
    prof = uniform_profile(2.0, 1.0)  # every segment major 2 -> fraction 1.0
    assert WgdTool().run(prof, {}).data["wgd"] is True
    prof_half = uniform_profile(1.0, 1.0)  # fraction 0.0
    assert WgdTool().run(prof_half, {"wgd.fraction": 0.3}).data["wgd"] is False


def test_custom_arm_altered_fraction_changes_calls() -> None:
    prof = busy_profile()
    strict = AneuploidyTool().run(prof, {"arm.altered_fraction": 1.0}).data["score"]
    loose = AneuploidyTool().run(prof, {"arm.altered_fraction": 0.5}).data["score"]
    assert strict <= AneuploidyTool().run(prof, {}).data["score"] <= loose
