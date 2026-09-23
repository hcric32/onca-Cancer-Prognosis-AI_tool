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


def test_missing_multiple_fields_formats_with_and() -> None:
    # Profile with only absolute CN (no allele-specific CN or purity)
    profile = make_profile([("1", 1, 1000, 2.0, None, None)])
    # Tool requiring both allele-specific CN and purity
    report = assess_capabilities(
        profile,
        [Needs("sig", {InputField.ALLELE_SPECIFIC_CN, InputField.PURITY})],
    )
    sig = next(i for i in report.items if i.tool_name == "sig")
    assert not sig.available
    # Should have exactly one "; and " and end with "."
    assert sig.message.count("; and ") == 1
    assert sig.message.endswith(".")
    assert sig.message.startswith("To unlock Sig, provide")
