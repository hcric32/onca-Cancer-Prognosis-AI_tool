"""Ploidy, fraction genome altered, and whole-genome doubling."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

from onca import params as P
from onca.errors import InsufficientDataError
from onca.evidence.model import Pointer, Source, ToolEvidence, custom_note, make_finding, param_text
from onca.evidence.segments import segment_id
from onca.genome import AUTOSOMES, autosomal_length
from onca.models import CopyNumberSegment, InputField, TumourProfile
from onca.precision import display
from onca.tools.base import Param, ToolOutput

LOW_COVERAGE = 0.8
PLOIDY_DISAGREEMENT = 0.3
# Defaults; must equal PARAMS["wgd.counted_major_cn" / "wgd.fraction" / "wgd.borderline"].default.
COUNTED_MAJOR_CN = 1.5
WGD_THRESHOLD = 0.5
WGD_BORDERLINE = 0.05


def autosomal_segments(profile: TumourProfile) -> list[CopyNumberSegment]:
    segs = [s for s in profile.segments if s.chromosome in AUTOSOMES]
    if not segs:
        raise InsufficientDataError(
            "No autosomal segments were found (only sex chromosomes), so genome-wide "
            "measures cannot be calculated."
        )
    return segs


def segment_weighted_ploidy(segs: Sequence[CopyNumberSegment]) -> float:
    """Length-weighted mean copy number of autosomal segments.

    Args:
        segs: Autosomal segments (from autosomal_segments()).

    Returns:
        Length-weighted mean copy number.
    """
    return sum(s.length * s.total_cn for s in segs) / sum(s.length for s in segs)


def ploidy_and_baseline(profile: TumourProfile) -> tuple[float, int]:
    """Caller ploidy if supplied, else length-weighted autosomal mean; baseline = round().

    This is the single source of ploidy and baseline for every tool. Python's ``round`` rounds
    halves to even, so a ploidy of 2.5 gives baseline 2 and 3.5 gives baseline 4.

    Tools then use one of two "altered" tests against the baseline:

    - ``round(total_cn) != baseline`` (fraction genome altered in PloidyTool, and wGII), where
      ``round`` is also half-to-even (CN 2.5 rounds to 2, CN 3.5 to 4);
    - ``total_cn >= baseline + 0.5`` for a gain and ``total_cn <= baseline - 0.5`` for a loss
      (aneuploidy arm calls and gene_cn gain/loss).

    The two agree for integer copy numbers (such as ASCAT's) and differ only for fractional
    values at exactly .5: CN 2.5 at baseline 2 is a gain for aneuploidy and gene_cn but
    unaltered for fraction genome altered and wGII.
    """
    segs = autosomal_segments(profile)
    estimated = segment_weighted_ploidy(segs)
    ploidy = profile.ploidy if profile.ploidy is not None else estimated
    return ploidy, round(ploidy)


def fraction_genome_altered(segs: Sequence[CopyNumberSegment], baseline: int) -> float:
    """Share of the segments' length whose rounded copy number differs from the baseline."""
    covered = sum(s.length for s in segs)
    return sum(s.length for s in segs if round(s.total_cn) != baseline) / covered


def autosomal_coverage(profile: TumourProfile, segs: Sequence[CopyNumberSegment]) -> float:
    """Compute fraction of autosomal genome covered by segments.

    Args:
        profile: Tumour profile with build information.
        segs: Autosomal segments.

    Returns:
        Fraction of autosomal genome covered (0 to 1).
    """
    covered = sum(s.length for s in segs)
    return covered / autosomal_length(profile.build)


class PloidyTool:
    """Ploidy and fraction of the genome altered.

    Notes:
        - ``data["purity"]`` is the caller- or user-supplied purity echoed back unchanged;
          Onca does not estimate purity.
        - The baseline copy number is ``round(ploidy)`` and each segment is compared as
          ``round(total_cn)``. Both use Python's ``round``, which rounds halves to even
          (2.5 -> 2, 3.5 -> 4).
    """

    name = "ploidy"
    title = "Ploidy and genome alteration"
    version = "1.0.0"
    citation = (
        "Length-weighted mean autosomal copy number; fraction of the autosomal genome whose "
        "rounded copy number differs from the rounded ploidy."
    )
    requires = frozenset({InputField.ABSOLUTE_CN})

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        segs = autosomal_segments(profile)
        estimated = segment_weighted_ploidy(segs)
        ploidy, baseline = ploidy_and_baseline(profile)
        source = "caller" if profile.ploidy is not None else "segments"
        altered = fraction_genome_altered(segs, baseline)
        coverage = autosomal_coverage(profile, segs)

        flags: list[str] = []
        if coverage < LOW_COVERAGE:
            flags.append("low_genome_coverage")
        if profile.ploidy is not None and abs(profile.ploidy - estimated) > PLOIDY_DISAGREEMENT:
            flags.append("caller_ploidy_differs_from_segments")

        return ToolOutput(
            data={
                # A supplied ploidy is kept exactly: re-runs read it back from here, and calls
                # on a cutoff change with a rounded one. Every display rounds it.
                "ploidy": ploidy if source == "caller" else round(ploidy, 4),
                "ploidy_source": source,
                "segment_weighted_ploidy": round(estimated, 4),
                "fraction_genome_altered": round(altered, 4),
                "purity": profile.purity,
                "autosomal_coverage": round(coverage, 4),
            },
            summary=(
                f"Estimated ploidy is {display('ploidy', ploidy)} (from {source}); "
                f"{display('fraction', altered)} of the autosomal genome differs from the baseline "
                f"copy number of {baseline}."
            ),
            qc_flags=flags,
        )


class WgdTool:
    name = "wgd"
    title = "Whole-genome doubling"
    version = "1.0.0"
    citation = (
        "Bielski et al., Nature Genetics 2018: WGD when the major-allele copy number is ≥2 "
        "across more than 50% of the autosomal genome. Onca counts a segment at 1.5 or more (2 or "
        "more after rounding); this was validated on whole-number copy number only."
    )
    requires = frozenset({InputField.ALLELE_SPECIFIC_CN})

    def run(self, profile: TumourProfile, params: Mapping[str, Param]) -> ToolOutput:
        counted = P.value(params, "wgd.counted_major_cn")
        cutoff = P.value(params, "wgd.fraction")
        borderline = P.value(params, "wgd.borderline")
        # Only autosomal segments with known alleles count; the denominator is their length.
        segs = [s for s in autosomal_segments(profile) if s.major_cn is not None]
        if not segs:
            raise InsufficientDataError(
                "No autosomal segment has allele-specific (major/minor) copy number."
            )
        covered = sum(s.length for s in segs)
        doubled = sum(s.length for s in segs if s.major_cn is not None and s.major_cn >= counted)
        doubled_idx = [
            i
            for i, s in enumerate(profile.segments)
            if s.chromosome in AUTOSOMES and s.major_cn is not None and s.major_cn >= counted
        ]
        fraction = doubled / covered
        wgd = fraction > cutoff
        coverage = autosomal_coverage(profile, segs)

        flags: list[str] = []
        if coverage < LOW_COVERAGE:
            flags.append("low_genome_coverage")
        if profile.allele_specific_fraction < 1.0:
            flags.append("partial_allele_specific_coverage")
        if abs(fraction - cutoff) <= borderline:
            flags.append("wgd_borderline")

        rule = (
            f"WGD when more than {display('fraction', cutoff)}"
            f"{custom_note('wgd.fraction', cutoff)} of the autosomal genome with known alleles "
            f"has major_cn >= {param_text('wgd.counted_major_cn', counted)}"
            f"{custom_note('wgd.counted_major_cn', counted)} "
            "(two or more copies after rounding)"
        )
        evidence = ToolEvidence(
            findings=[
                make_finding(
                    kind="fraction",
                    value=fraction,
                    id="wgd",
                    title="Whole-genome doubling",
                    tool=self.name,
                    call="yes" if wgd else "no",
                    rule=rule,
                    threshold=cutoff,
                    margin=fraction - cutoff,
                    margin_units="fraction of autosomal genome",
                    borderline=abs(fraction - cutoff) <= borderline,
                    borderline_margin=borderline,
                    evidence=[
                        Pointer(
                            table="segments",
                            key_column="segment_id",
                            keys=[segment_id(i) for i in doubled_idx],
                        )
                    ],
                    source=Source(input_columns=["major_cn", "minor_cn"], citation=self.citation),
                )
            ]
        )

        verdict = "has likely undergone" if wgd else "shows no evidence of"
        return ToolOutput(
            data={
                "wgd": wgd,
                "fraction_major_cn_ge_2": round(fraction, 4),
                "criterion": "bielski_2018",
            },
            summary=(
                f"This tumour {verdict} whole-genome doubling: the major allele has two or more "
                f"copies across {display('fraction', fraction)} of the autosomal genome "
                f"(threshold {display('fraction', cutoff)})."
            ),
            qc_flags=flags,
            evidence=evidence,
        )
