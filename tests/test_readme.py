"""The README's examples must do what the text beside them says."""

import re
from pathlib import Path

from onca import params as P
from onca.figures.options import parse_option_set, resolve_options

README = (Path(__file__).parents[1] / "README.md").read_text(encoding="utf-8")


def test_every_set_example_changes_a_setting() -> None:
    examples = re.findall(r"--set (\S+=\S+)", README)
    assert len(examples) >= 3
    for item in examples:
        if item.startswith("fig."):
            key = item.partition("=")[0]
            changed = resolve_options({}, parse_option_set([item]))[key]
            assert changed != resolve_options({}, {})[key], item
            continue
        ((key, value),) = P.parse_set([item]).items()
        if key.startswith("compare."):
            assert P.resolve_compare_params({key: value})[key] != P.COMPARE_PARAMS[key].default
        else:
            P.resolve_user_params({key: value})
            assert float(str(value)) != P.PARAMS[key].default, item
