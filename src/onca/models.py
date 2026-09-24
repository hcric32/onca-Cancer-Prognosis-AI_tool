"""Canonical, validated representations of the user's tumour data."""

from __future__ import annotations

from enum import StrEnum

from pydantic import BaseModel, ConfigDict, Field, model_validator

from onca.genome import AUTOSOMES, GenomeBuild

ALLELE_SUM_TOLERANCE = 0.5
# Allele-specific analyses run when segments with known major/minor copy number cover at
# least this fraction of the covered autosomal genome (sex chromosomes are ignored).
ALLELE_SPECIFIC_MIN_FRACTION = 0.8


class InputField(StrEnum):
    ABSOLUTE_CN = "absolute_copy_number"
    ALLELE_SPECIFIC_CN = "allele_specific_copy_number"
    PURITY = "purity"


class CopyNumberSegment(BaseModel):
    model_config = ConfigDict(frozen=True)

    chromosome: str
    start: int = Field(ge=1)
    end: int = Field(ge=1)
    total_cn: float = Field(ge=0)
    major_cn: float | None = Field(default=None, ge=0)
    minor_cn: float | None = Field(default=None, ge=0)

    @model_validator(mode="after")
    def _check(self) -> CopyNumberSegment:
        if self.end < self.start:
            raise ValueError(f"segment end {self.end} is before start {self.start}")
        if (self.major_cn is None) != (self.minor_cn is None):
            raise ValueError("major_cn and minor_cn must both be given or both be missing")
        if (
            self.major_cn is not None
            and self.minor_cn is not None
            and (abs(self.major_cn + self.minor_cn - self.total_cn) > ALLELE_SUM_TOLERANCE)
        ):
            raise ValueError(
                f"major_cn + minor_cn ({self.major_cn + self.minor_cn}) does not match "
                f"total_cn ({self.total_cn})"
            )
        return self

    @property
    def length(self) -> int:
        return self.end - self.start + 1


class TumourProfile(BaseModel):
    model_config = ConfigDict(frozen=True)

    sample_label: str
    build: GenomeBuild
    source_format: str
    segments: tuple[CopyNumberSegment, ...]
    input_sha256: str
    purity: float | None = Field(default=None, gt=0, le=1)
    ploidy: float | None = Field(default=None, gt=0)
    ingest_notes: tuple[str, ...] = ()

    @property
    def allele_specific_fraction(self) -> float:
        """Fraction of the covered autosomal length whose major/minor copy number is known."""
        autosomal = [s for s in self.segments if s.chromosome in AUTOSOMES]
        covered = sum(s.length for s in autosomal)
        if covered == 0:
            return 0.0
        return sum(s.length for s in autosomal if s.major_cn is not None) / covered

    @property
    def has_allele_specific(self) -> bool:
        return self.allele_specific_fraction >= ALLELE_SPECIFIC_MIN_FRACTION

    def available_fields(self) -> frozenset[InputField]:
        fields = {InputField.ABSOLUTE_CN}
        if self.has_allele_specific:
            fields.add(InputField.ALLELE_SPECIFIC_CN)
        if self.purity is not None:
            fields.add(InputField.PURITY)
        return frozenset(fields)
