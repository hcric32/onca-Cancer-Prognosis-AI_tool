from collections.abc import Mapping

from onca.capability import assess_capabilities
from onca.models import InputField, TumourProfile
from onca.tools.base import Param, ToolOutput
from tests.helpers import make_profile


class Needs:
    version = "1"
    citation = "-"

    def __init__(self, name: str, requires: set[InputField]) -> None:
        self.name = name
        self.title = name.title()
        self.requires = frozenset(requires)

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        raise NotImplementedError


def test_reports_available_and_unlockable_tools() -> None:
    profile = make_profile([("1", 1, 1000, 2.0, None, None)])
    report = assess_capabilities(
        profile,
        [Needs("ploidy", {InputField.ABSOLUTE_CN}), Needs("wgd", {InputField.ALLELE_SPECIFIC_CN})],
    )
    assert report.available_tool_names() == {"ploidy"}
    wgd = next(i for i in report.items if i.tool_name == "wgd")
    assert wgd.missing == [InputField.ALLELE_SPECIFIC_CN]
    assert wgd.message.startswith("To unlock Wgd, provide allele-specific copy number")
    ploidy = next(i for i in report.items if i.tool_name == "ploidy")
    assert ploidy.message == "Ploidy can run with the files provided."
