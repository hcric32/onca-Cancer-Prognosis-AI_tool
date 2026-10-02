"""Pseudonymous references for what leaves the machine (M1b §4.1)."""

from __future__ import annotations


class Pseudonyms:
    """Maps real result IDs (which contain an input-hash prefix) to r1, r2, ... per session."""

    SAMPLE = "sample_1"

    def __init__(self) -> None:
        self._to_ref: dict[str, str] = {}
        self._to_real: dict[str, str] = {}

    def result_ref(self, result_id: str) -> str:
        if result_id not in self._to_ref:
            ref = f"r{len(self._to_ref) + 1}"
            self._to_ref[result_id] = ref
            self._to_real[ref] = result_id
        return self._to_ref[result_id]

    def real_result_id(self, ref: str) -> str | None:
        return self._to_real.get(ref)

    @property
    def refs(self) -> frozenset[str]:
        return frozenset(self._to_real)
