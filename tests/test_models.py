import pytest
from pydantic import ValidationError

from onca.models import CopyNumberSegment, InputField
from tests.helpers import make_profile


def test_segment_length_is_inclusive() -> None:
    assert CopyNumberSegment(chromosome="1", start=1, end=100, total_cn=2).length == 100


def test_segment_rejects_end_before_start() -> None:
    with pytest.raises(ValidationError):
        CopyNumberSegment(chromosome="1", start=100, end=50, total_cn=2)


def test_segment_requires_both_alleles_or_neither() -> None:
    with pytest.raises(ValidationError, match="both"):
        CopyNumberSegment(chromosome="1", start=1, end=10, total_cn=2, major_cn=1)


def test_segment_rejects_inconsistent_alleles() -> None:
    with pytest.raises(ValidationError, match="major_cn \\+ minor_cn"):
        CopyNumberSegment(chromosome="1", start=1, end=10, total_cn=2, major_cn=3, minor_cn=1)


def test_available_fields() -> None:
    total_only = make_profile([("1", 1, 1000, 2.0, None, None)])
    assert total_only.available_fields() == frozenset({InputField.ABSOLUTE_CN})
    full = make_profile([("1", 1, 1000, 2.0, 1.0, 1.0)], purity=0.6)
    assert full.available_fields() == frozenset(
        {InputField.ABSOLUTE_CN, InputField.ALLELE_SPECIFIC_CN, InputField.PURITY}
    )
