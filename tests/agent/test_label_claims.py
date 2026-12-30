"""What the model may say about the two labels (paired review, 2026-12-28): a sentence that claims
support is about one result, and that result's label must say so. Mixed sentences are removed."""

from __future__ import annotations

import pytest

from onca.agent.grounding import OVERSTATED, check_claim
from tests.agent.test_grounding_closing import _claim, _reviewed

# a: ploidy, evidence disagrees; b: FGA, not recorded and not tested; c: wGII, evidence agrees.
KEPT = [
    ("Independent evidence agrees with wGII {c}.", ["c", "r1"]),
    ("Independent evidence agrees with wGII.", ["a", "c"]),  # judged by the one it names
    ("wGII {c} is supported by independent evidence. Ploidy {a} is not.", ["a", "c"]),
    ("wGII {c} was correctly calculated and independent evidence agrees.", ["c"]),
    ("Independent evidence disagrees with ploidy {a}.", ["a"]),
    ("Ploidy {a} was calculated correctly, but independent evidence disagrees.", ["a"]),
    # denials
    ("Ploidy {a} is not validated.", ["a"]),
    ("FGA {b} is not proven, confirmed or validated.", ["b"]),
    ("FGA {b} is high and not supported by independent evidence.", ["b"]),
    ("FGA {b} has not been independently confirmed.", ["b"]),
    ("Ploidy is not supported by independent evidence.", ["a", "c"]),
    ("Neither ploidy {a} nor FGA {b} is supported by independent evidence.", ["a", "b"]),
    ("No measure here, including ploidy {a}, is supported by independent evidence.", ["a"]),
    ("None of these, ploidy {a} included, is validated.", ["a"]),
    ("No independent evidence supports FGA {b}.", ["b"]),
    ("This does not mean that ploidy {a} is validated.", ["a"]),
    # open
    ("It is not known whether or not ploidy {a} is supported by independent evidence.", ["a"]),
    ("Whether independent evidence agrees with FGA {b} is unknown.", ["b"]),
    # the label's own words
    ("For FGA {b}, calculated correctly is not recorded.", ["b"]),
    ("For FGA {b}, the 'calculated correctly' label is not recorded.", ["b"]),
    ("Calculated correctly has not been recorded for FGA {b}.", ["b"]),
    # definitions
    ("'Calculated correctly' means that the arithmetic was checked.", ["b"]),
    ("Validated means that an older check was passed.", ["g1"]),
]
REMOVED = [
    ("Ploidy {a} is validated.", ["a"]),
    ("Ploidy {a} and wGII {c} are validated.", ["a", "c"]),
    ("Ploidy {a} has no caveat and is supported by independent evidence.", ["a"]),
    ("Ploidy {a} is not borderline and is supported by independent evidence.", ["a"]),
    ("No doubling was found and ploidy {a} is supported by independent evidence.", ["a"]),
    ("No caveat applies, so ploidy {a} is supported by independent evidence.", ["a"]),
    ("It is not surprising that ploidy {a} is validated.", ["a"]),
    ("Ploidy {a} is not only validated but also high.", ["a"]),
    ("Ploidy {a} is validated: no caveat applies.", ["a"]),
    ("FGA {b} was correctly calculated.", ["b"]),
    ("Ploidy {a} is independently confirmed.", ["a"]),
    ("For ploidy {a}, independent evidence is in agreement.", ["a"]),
    # another result's label
    ("wGII is {c}; ploidy is supported by independent evidence.", ["c"]),
    ("Ploidy is supported by independent evidence.", ["c"]),
    ("Independent evidence agrees with ploidy but disagrees with wGII.", ["c", "a"]),
    # not a definition
    ("The doubling called here is validated.", ["g1"]),
    ("Ploidy {a}, called by Onca, is validated.", ["a"]),
    ("The label 'validated' applies to ploidy {a}.", ["a"]),
    # true, but about two results at once (Harry, 2026-12-28: one result per sentence)
    ("Independent evidence agrees with wGII but disagrees with ploidy.", ["c", "a"]),
    ("Independent evidence agrees with wGII {c} and disagrees with ploidy {a}.", ["c", "a"]),
    ("Independent evidence disagrees with ploidy {a} but supports wGII {c}.", ["c", "a"]),
    ("Only wGII {c}, not ploidy {a}, is supported by independent evidence.", ["c", "a"]),
    ("Independent evidence agrees with wGII {c}, unlike ploidy {a}.", ["c", "a"]),
    ("Ploidy {a} is not supported by independent evidence, but wGII {c} is.", ["a", "c"]),
    # ... because its mirror image must never pass
    ("wGII {c} is not supported by independent evidence, but ploidy {a} is.", ["a", "c"]),
]


@pytest.mark.parametrize(("text", "cites"), KEPT)
def test_true_sentences_about_one_result_are_kept(text: str, cites: list[str]) -> None:
    assert check_claim(_claim(text, cites), _reviewed()) is None


@pytest.mark.parametrize(("text", "cites"), REMOVED)
def test_overclaims_and_mixed_sentences_are_removed(text: str, cites: list[str]) -> None:
    assert check_claim(_claim(text, cites), _reviewed()) == OVERSTATED
