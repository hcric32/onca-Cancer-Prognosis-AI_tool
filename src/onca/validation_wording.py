"""The one wording of the two labels, "calculated correctly" and "independent evidence"
(label split, 2026-12-27). Every display calls ``label_words``; none writes its own."""

from __future__ import annotations

from onca.validation_status import calculation_label, independent_label

CUSTOM_REASON = "custom settings, which no check covers"
OUTSIDE_REASON = "input of a kind no check covers"
# The only input outside validation that a check did cover: it failed (cin_whole_number).
WHOLE_NUMBER_CIN = "no (whole-number copy number loses detail the method needs)"


def _words(calculation: str, independent: str) -> str:
    return f"calculated correctly: {calculation}; independent evidence: {independent}"


def label_words(key: str, *, custom: bool = False, outside: bool = False) -> str:
    """Both labels for a tool or feature key. ``custom``: the result used custom settings;
    ``outside``: its input is outside what the method was checked on. Neither may read as a pass."""
    if custom:
        return _words("not tested", f"not tested ({CUSTOM_REASON})")
    if outside:
        if key.split(".", 1)[0] == "cin_signatures":
            return _words(WHOLE_NUMBER_CIN, "not tested")
        return _words("not tested", f"not tested ({OUTSIDE_REASON})")
    label = independent_label(key)
    text: str = label.answer
    if label.sources:
        text += f" ({'; '.join(label.sources)})"
    if label.limit:
        text += f", {label.limit}"
    return _words(calculation_label(key), text)
