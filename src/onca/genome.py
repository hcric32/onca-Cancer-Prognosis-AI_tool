"""Reference genome builds and chromosome definitions."""

from __future__ import annotations

from enum import StrEnum


class GenomeBuild(StrEnum):
    GRCH37 = "GRCh37"
    GRCH38 = "GRCh38"


AUTOSOMES: tuple[str, ...] = tuple(str(i) for i in range(1, 23))
CHROMOSOMES: tuple[str, ...] = (*AUTOSOMES, "X", "Y")

_LENGTHS: dict[GenomeBuild, dict[str, int]] = {
    GenomeBuild.GRCH37: {
        "1": 249_250_621,
        "2": 243_199_373,
        "3": 198_022_430,
        "4": 191_154_276,
        "5": 180_915_260,
        "6": 171_115_067,
        "7": 159_138_663,
        "8": 146_364_022,
        "9": 141_213_431,
        "10": 135_534_747,
        "11": 135_006_516,
        "12": 133_851_895,
        "13": 115_169_878,
        "14": 107_349_540,
        "15": 102_531_392,
        "16": 90_354_753,
        "17": 81_195_210,
        "18": 78_077_248,
        "19": 59_128_983,
        "20": 63_025_520,
        "21": 48_129_895,
        "22": 51_304_566,
        "X": 155_270_560,
        "Y": 59_373_566,
    },
    GenomeBuild.GRCH38: {
        "1": 248_956_422,
        "2": 242_193_529,
        "3": 198_295_559,
        "4": 190_214_555,
        "5": 181_538_259,
        "6": 170_805_979,
        "7": 159_345_973,
        "8": 145_138_636,
        "9": 138_394_717,
        "10": 133_797_422,
        "11": 135_086_622,
        "12": 133_275_309,
        "13": 114_364_328,
        "14": 107_043_718,
        "15": 101_991_189,
        "16": 90_338_345,
        "17": 83_257_441,
        "18": 80_373_285,
        "19": 58_617_616,
        "20": 64_444_167,
        "21": 46_709_983,
        "22": 50_818_468,
        "X": 156_040_895,
        "Y": 57_227_415,
    },
}

_BUILD_ALIASES: dict[str, GenomeBuild] = {
    "hg19": GenomeBuild.GRCH37,
    "grch37": GenomeBuild.GRCH37,
    "b37": GenomeBuild.GRCH37,
    "hg38": GenomeBuild.GRCH38,
    "grch38": GenomeBuild.GRCH38,
}


def parse_build(raw: str) -> GenomeBuild:
    try:
        return _BUILD_ALIASES[raw.strip().lower()]
    except KeyError:
        raise ValueError(f"Unknown genome build {raw!r}. Use hg19/GRCh37 or hg38/GRCh38.") from None


def to_ucsc(build: GenomeBuild) -> str:
    return "hg19" if build is GenomeBuild.GRCH37 else "hg38"


def chromosome_length(build: GenomeBuild, chrom: str) -> int:
    return _LENGTHS[build][chrom]


def autosomal_length(build: GenomeBuild) -> int:
    return sum(_LENGTHS[build][c] for c in AUTOSOMES)


_NON_STANDARD_NAMES = frozenset({"M", "MT", "HS37D5", "EBV"})
_NON_STANDARD_PREFIXES = ("GL", "KI", "UN")
_NON_STANDARD_SUFFIXES = ("_RANDOM", "_ALT")


def is_nonstandard_contig(raw: object) -> bool:
    """Mitochondrial, unplaced, unlocalised, alternate and decoy contigs (e.g. chrM, GL*,
    KI*, *_random, *_alt, chrUn*, hs37d5, EBV). These are ignored rather than rejected."""
    text = str(raw).strip()
    if text.lower().startswith("chr"):
        text = text[3:]
    upper = text.upper()
    return (
        upper in _NON_STANDARD_NAMES
        or upper.startswith(_NON_STANDARD_PREFIXES)
        or upper.endswith(_NON_STANDARD_SUFFIXES)
    )


def normalise_chromosome(raw: object) -> str:
    text = str(raw).strip()
    if text.lower().startswith("chr"):
        text = text[3:]
    text = {"23": "X", "24": "Y"}.get(text, text).upper()
    if text not in CHROMOSOMES:
        raise ValueError(f"Unrecognised chromosome: {raw!r}")
    return text
