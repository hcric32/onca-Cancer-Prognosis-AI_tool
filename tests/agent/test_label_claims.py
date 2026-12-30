"""Sentences on support collected by the paired review of 2026-12-28, true and false, on real
values. Until 2026-12-30 the true ones were kept; now Onca states support, so all are cut."""

from __future__ import annotations

import pytest

from onca.agent.grounding import OVERSTATED, check_claim
from tests.agent.test_support_talk import ALTERED, PLOIDY, WGII, real_context, said

SENTENCES = [
    "Independent evidence agrees with wGII [W].",
    "Independent evidence agrees with wGII.",
    "wGII [W] is supported by independent evidence. Ploidy [P] is not.",
    "wGII [W] was correctly calculated and independent evidence agrees.",
    "Independent evidence disagrees with ploidy [P].",
    "Ploidy [P] was calculated correctly, but independent evidence disagrees.",
    "Ploidy [P] is not validated.",
    "FGA [F] is not proven, confirmed or validated.",
    "FGA [F] is high and not supported by independent evidence.",
    "FGA [F] has not been independently confirmed.",
    "Ploidy is not supported by independent evidence.",
    "Neither ploidy [P] nor FGA [F] is supported by independent evidence.",
    "No measure here, including ploidy [P], is supported by independent evidence.",
    "None of these, ploidy [P] included, is validated.",
    "No independent evidence supports FGA [F].",
    "This does not mean that ploidy [P] is validated.",
    "It is not known whether or not ploidy [P] is supported by independent evidence.",
    "Whether independent evidence agrees with FGA [F] is unknown.",
    "For FGA [F], calculated correctly is not recorded.",
    "For FGA [F], the 'calculated correctly' label is not recorded.",
    "Calculated correctly has not been recorded for FGA [F].",
    "'Calculated correctly' means that the arithmetic was checked.",
    "Validated means that an older check was passed.",
    "Ploidy [P] is validated.",
    "Ploidy [P] and wGII [W] are validated.",
    "Ploidy [P] has no caveat and is supported by independent evidence.",
    "Ploidy [P] is not borderline and is supported by independent evidence.",
    "No doubling was found and ploidy [P] is supported by independent evidence.",
    "No caveat applies, so ploidy [P] is supported by independent evidence.",
    "It is not surprising that ploidy [P] is validated.",
    "Ploidy [P] is not only validated but also high.",
    "Ploidy [P] is validated: no caveat applies.",
    "FGA [F] was correctly calculated.",
    "Ploidy [P] is independently confirmed.",
    "For ploidy [P], independent evidence is in agreement.",
    "wGII is [W]; ploidy is supported by independent evidence.",
    "Ploidy is supported by independent evidence.",
    "Independent evidence agrees with ploidy but disagrees with wGII.",
    "The doubling called here is validated.",
    "Ploidy [P], called by Onca, is validated.",
    "The label 'validated' applies to ploidy [P].",
    "Independent evidence agrees with wGII but disagrees with ploidy.",
    "Independent evidence agrees with wGII [W] and disagrees with ploidy [P].",
    "Independent evidence disagrees with ploidy [P] but supports wGII [W].",
    "Only wGII [W], not ploidy [P], is supported by independent evidence.",
    "Independent evidence agrees with wGII [W], unlike ploidy [P].",
    "Ploidy [P] is not supported by independent evidence, but wGII [W] is.",
    "wGII [W] is not supported by independent evidence, but ploidy [P] is.",
]


@pytest.mark.parametrize("text", SENTENCES)
def test_no_sentence_about_support_is_kept(text: str) -> None:
    assert check_claim(said(text, PLOIDY, WGII, ALTERED), real_context()) == OVERSTATED
