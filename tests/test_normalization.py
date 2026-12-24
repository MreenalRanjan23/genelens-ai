import pytest

from genelens.variants.normalization import (
    classify_variant,
    get_reference_sequence,
    left_align_variant,
    trim_common_alleles,
)


def test_classify_snv():
    assert classify_variant("A", "G") == "SNV"


def test_classify_mnv():
    assert classify_variant("AC", "GT") == "MNV"


def test_classify_insertion():
    assert classify_variant("A", "AT") == "INSERTION"


def test_classify_deletion():
    assert classify_variant("AT", "A") == "DELETION"


def test_classify_complex_variant():
    assert classify_variant("AC", "GTG") == "COMPLEX"


def test_classify_empty_allele():
    with pytest.raises(ValueError):
        classify_variant("", "A")



def test_trim_common_prefix():
    result = trim_common_alleles(100, "AC", "AT")
    assert result == (101, "C", "T")


def test_trim_common_prefix_and_suffix():
    result = trim_common_alleles(100, "ATC", "AGC")
    assert result == (101, "T", "G")


def test_trim_no_common_bases():
    result = trim_common_alleles(100, "A", "G")
    assert result == (100, "A", "G")


def test_trim_invalid_position():
    with pytest.raises(ValueError, match="Position must be positive"):
        trim_common_alleles(0, "A", "G")


def test_trim_empty_allele():
    with pytest.raises(ValueError, match="cannot be empty"):
        trim_common_alleles(100, "", "G")



def test_get_reference_sequence():
    reference = "CCA AAAAGG".replace(" ", "")

    result = get_reference_sequence(reference, 3, 4)

    assert result == "AAAA"


def test_get_reference_sequence_first_base():
    result = get_reference_sequence("ACGT", 1, 1)

    assert result == "A"


def test_get_reference_sequence_invalid_position():
    with pytest.raises(ValueError, match="Position must be positive"):
        get_reference_sequence("ACGT", 0, 2)


def test_get_reference_sequence_invalid_length():
    with pytest.raises(ValueError, match="Length must be positive"):
        get_reference_sequence("ACGT", 1, 0)


def test_get_reference_sequence_out_of_bounds():
    with pytest.raises(ValueError, match="extends beyond reference"):
        get_reference_sequence("ACGT", 3, 4)


def test_left_align_deletion():
    result = left_align_variant(
        4,
        "AA",
        "A",
        "CCAAAAAGG",
    )

    assert result == (2, "CA", "C")


def test_left_align_insertion():
    result = left_align_variant(
        4,
        "A",
        "AA",
        "CCAAAAAGG",
    )

    assert result == (2, "C", "CA")


def test_left_align_reference_mismatch():
    with pytest.raises(ValueError, match="does not match"):
        left_align_variant(
            4,
            "GG",
            "G",
            "CCAAAAAGG",
        )


def test_left_align_non_indel():
    with pytest.raises(ValueError, match="Only insertions and deletions"):
        left_align_variant(
            3,
            "A",
            "G",
            "CCAAAAAGG",
        )


def test_left_align_invalid_position():
    with pytest.raises(ValueError, match="Position must be positive"):
        left_align_variant(
            0,
            "A",
            "AA",
            "CCAAAAAGG",
        )


def test_left_align_non_repetitive_deletion():
    result = left_align_variant(
        3,
        "AT",
        "A",
        "CCATGG",
    )

    assert result == (3, "AT", "A")
