"""Chromosomal-instability signatures with pluggable back-ends (spec §6.3)."""

from __future__ import annotations

import json
import tempfile
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Protocol

from pydantic import BaseModel

from onca.errors import BackendUnavailableError, InsufficientDataError, ToolError
from onca.genome import AUTOSOMES, to_ucsc
from onca.models import InputField, TumourProfile
from onca.precision import display
from onca.tools.base import INPUT_OUTSIDE_VALIDATION, Param, ToolOutput
from onca.tools.r_runner import r_package_installed, r_script, run_rscript

MIN_CN_EVENTS = 20
# Below this many events a small change to the input can take a tumour under the minimum, so its
# signatures may not be stable (cin_stability.py, 2026-12-24; seen after the results, not preset).
FEW_CN_EVENTS = 25
TOP_N = 3
DREWS_PACKAGE = "CINSignatureQuantification"
ROUNDED_INPUT_NOTE = (
    " Copy number was supplied as whole numbers, which the method was not designed for: "
    "CX7 and CX14 depend on copy-number changes smaller than one copy, so they cannot be "
    "detected and are withheld, and the other signatures are approximate."
)
PARTLY_ROUNDED_INPUT_NOTE = (
    " Copy number was supplied partly as whole numbers, which the method was not designed for: "
    "CX7 and CX14 depend on copy-number changes smaller than one copy, so they may be missed and "
    "are withheld, and the other signatures are approximate."
)


def partly_rounded(summary: str | None) -> bool:
    """Whether the CIN tool said only some copy numbers are whole: it sets the same flags as for
    whole-number input, the case a check covered."""
    return PARTLY_ROUNDED_INPUT_NOTE in (summary or "")


# Input is partly rounded when more than this share of its altered autosomal segments sits exactly
# on a whole number. Copy numbers 0 and 2 say nothing: the Drews et al. segments hold exact 0s and
# 2s but no other whole number (0 of 6,335 tumours). The allowance is for values that land on a
# whole number by chance, for example when a caller writes two decimals.
MAX_WHOLE_NUMBER_SHARE = 0.1
UNINFORMATIVE_CN = (0.0, 2.0)
# Signatures driven by sub-integer copy-number changes (changepoint components 1-2): always
# exactly zero on whole-number input (validation log, 2026-10-01).
WITHHELD_ON_ROUNDED_INPUT = ("CX7", "CX14")
WITHHELD_REASON = "cannot be detected from whole-number copy number"
DREWS_UNAVAILABLE = (
    "The CIN signature package (academic, non-commercial licence) is not installed. "
    "Academic users: `ONCA_ACCEPT_DREWS_LICENCE=academic pixi run install-drews`."
)


class BatchResult(BaseModel):
    package_version: str
    activities: dict[str, dict[str, float]]
    excluded: list[str]


class CinBackend(Protocol):
    name: str
    citation: str
    licence_notice: str
    unavailable_reason: str

    def available(self) -> bool:
        """Whether the back-end can run on this machine."""
        ...

    def quantify_many(self, profiles: Sequence[TumourProfile]) -> BatchResult: ...


EVENT_CHROMOSOMES = frozenset((*AUTOSOMES, "X"))
# The package treats copy number strictly between 1.9 and 2.1 as 2.
DIPLOID_WIGGLE = 0.1


def count_cn_events(profile: TumourProfile) -> int:
    """Copy-number events as the Drews package counts them for its 'quiet sample' filter.

    On chromosomes 1-22 and X, copy number strictly between 1.9 and 2.1 becomes 2, neighbouring
    segments with equal copy number are merged (also across a gap in the segments), and every
    remaining segment that is not at 2 is one event. Checked against CINSignatureQuantification
    1.2.0 (smoothAndMergeSegments, removeQuietSamples).
    """
    events = 0
    previous: tuple[str, float] | None = None
    for s in profile.segments:
        if s.chromosome not in EVENT_CHROMOSOMES:
            continue
        cn = 2.0 if 2 - DIPLOID_WIGGLE < s.total_cn < 2 + DIPLOID_WIGGLE else s.total_cn
        if (s.chromosome, cn) != previous and cn != 2:
            events += 1
        previous = (s.chromosome, cn)
    return events


def has_rounded_copy_number(profile: TumourProfile) -> bool:
    """True when every autosomal total copy number is a whole number.

    Drews et al. defined the signatures on unrounded absolute copy number; the package warns
    that rounded input may not be comparable.
    """
    autosomal = [s.total_cn for s in profile.segments if s.chromosome in AUTOSOMES]
    return bool(autosomal) and all(float(v).is_integer() for v in autosomal)


def is_partly_rounded(profile: TumourProfile) -> bool:
    """True when some segments, but not all, carry whole-number copy number (for example a table
    of whole-number clonal segments with a few averaged subclonal ones)."""
    altered = [
        s.total_cn
        for s in profile.segments
        if s.chromosome in AUTOSOMES and s.total_cn not in UNINFORMATIVE_CN
    ]
    whole = sum(1 for v in altered if float(v).is_integer())
    return not has_rounded_copy_number(profile) and whole > MAX_WHOLE_NUMBER_SHARE * len(altered)


class DrewsBackend:
    name = "drews2022"
    citation = "Drews et al., A pan-cancer compendium of chromosomal instability, Nature 2022"
    licence_notice = (
        "CIN signatures computed with CINSignatureQuantification (academic, non-commercial "
        "licence; commercial use requires a licence from the copyright holders)."
    )

    unavailable_reason = DREWS_UNAVAILABLE

    def __init__(self, timeout_s: int = 1800) -> None:
        self.timeout_s = timeout_s
        self._available: bool | None = None

    def available(self) -> bool:
        """Probe (once per instance) whether R can load the Drews package."""
        if self._available is None:
            self._available = r_package_installed(DREWS_PACKAGE)
        return self._available

    def quantify_many(self, profiles: Sequence[TumourProfile]) -> BatchResult:
        builds = {p.build for p in profiles}
        if len(builds) != 1:
            raise ToolError("All profiles in one batch must share a genome build.")
        # R sees neutral ids: a label can hold characters R reads as quotes, comments or missing.
        labels = {f"s{i}": p.sample_label for i, p in enumerate(profiles)}
        with tempfile.TemporaryDirectory(prefix="onca-cin-") as tmp:
            inp, out = Path(tmp) / "segments.tsv", Path(tmp) / "result.json"
            with inp.open("w") as fh:
                fh.write("chromosome\tstart\tend\tsegVal\tsample\n")
                for sample_id, p in zip(labels, profiles, strict=True):
                    for s in p.segments:
                        fh.write(f"{s.chromosome}\t{s.start}\t{s.end}\t{s.total_cn}\t{sample_id}\n")
            run_rscript(
                r_script("cin_signatures_drews.R"),
                [str(inp), str(out), to_ucsc(builds.pop())],
                timeout_s=self.timeout_s,
            )
            payload = json.loads(out.read_text())
        if "error" in payload:
            raise ToolError(f"CIN signature quantification failed: {payload['error']}")
        activities = payload.get("activities") or {}
        return BatchResult(
            package_version=payload["package_version"],
            activities={
                labels[k]: {sig: float(v) for sig, v in a.items()} for k, a in activities.items()
            },
            excluded=[labels[k] for k in payload.get("excluded") or []],
        )


class CinSignatureTool:
    name = "cin_signatures"
    title = "Chromosomal instability (CIN) signatures"
    version = "1.1.0"
    requires = frozenset({InputField.ABSOLUTE_CN})

    def __init__(self, backend: CinBackend) -> None:
        self.backend = backend
        self.citation = backend.citation

    def backend_unavailable_reason(self) -> str | None:
        return None if self.backend.available() else self.backend.unavailable_reason

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        if (why := self.backend_unavailable_reason()) is not None:
            raise BackendUnavailableError(why)
        events = count_cn_events(profile)
        if events < MIN_CN_EVENTS:
            raise InsufficientDataError(
                f"This tumour has {events} copy-number events; CIN signatures need at least "
                f"{MIN_CN_EVENTS} to be estimated reliably (Drews et al. 2022). A quiet, "
                "near-diploid genome is itself informative and is described in the ploidy results."
            )
        batch = self.backend.quantify_many([profile])
        activities = batch.activities.get(profile.sample_label)
        if activities is None:
            raise InsufficientDataError(
                "The CIN signature method excluded this sample because it has too few "
                "copy-number events after segment smoothing."
            )
        all_rounded = has_rounded_copy_number(profile)
        rounded = all_rounded or is_partly_rounded(profile)
        withheld: dict[str, str] = {}
        if rounded:
            withheld = {s: WITHHELD_REASON for s in WITHHELD_ON_ROUNDED_INPUT if s in activities}
            activities = {k: v for k, v in activities.items() if k not in withheld}
        top = sorted(activities.items(), key=lambda kv: (-kv[1], kv[0]))[:TOP_N]
        summary = (
            "Strongest CIN signatures: "
            + ", ".join(f"{k} ({display('activity', v)})" for k, v in top)
            + "."
        )
        flags: list[str] = []
        data: dict[str, object] = {
            "backend": self.backend.name,
            "activities": activities,
            "licence_notice": self.backend.licence_notice,
        }
        if events < FEW_CN_EVENTS:
            flags.append("few_cn_events")
            summary += (
                f" This tumour has only {events} copy-number events (the minimum is "
                f"{MIN_CN_EVENTS}), so its signatures may not be stable: a small change to the "
                "segments could leave too few events for any result."
            )
        if rounded:
            flags += ["rounded_copy_number_input", INPUT_OUTSIDE_VALIDATION]
            summary += ROUNDED_INPUT_NOTE if all_rounded else PARTLY_ROUNDED_INPUT_NOTE
            data["withheld"] = withheld
        return ToolOutput(
            data=data,
            summary=summary,
            qc_flags=flags,
            dependencies={"CINSignatureQuantification": batch.package_version},
            backend=self.backend.name,
        )
