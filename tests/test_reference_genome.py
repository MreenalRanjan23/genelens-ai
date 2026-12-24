
import pytest

from genelens.sequences.reference_genome import ReferenceGenome


@pytest.fixture
def reference_genome():
    return ReferenceGenome("tests/fixtures/synthetic_reference.fasta")


def test_load_reference_genome(reference_genome):
    assert reference_genome.get_chromosomes() == ["chr1", "chr2"]


def test_get_sequence(reference_genome):
    assert reference_genome.get_sequence("chr1", 1, 5) == "ATGCG"


def test_get_sequence_middle_region(reference_genome):
    assert reference_genome.get_sequence("chr1", 2, 6) == "TGCGT"


def test_get_sequence_invalid_chromosome(reference_genome):
    with pytest.raises(ValueError, match="Chromosome not found"):
        reference_genome.get_sequence("chr3", 1, 5)


def test_get_sequence_invalid_coordinates(reference_genome):
    with pytest.raises(ValueError, match="positive"):
        reference_genome.get_sequence("chr1", 0, 5)


def test_get_sequence_end_before_start(reference_genome):
    with pytest.raises(ValueError, match="before start"):
        reference_genome.get_sequence("chr1", 10, 5)


def test_get_sequence_out_of_bounds(reference_genome):
    with pytest.raises(ValueError, match="beyond chromosome"):
        reference_genome.get_sequence("chr1", 1, 100)


def test_validate_matching_reference_allele(reference_genome):
    assert reference_genome.validate_reference_allele(
        "chr1", 1, "ATG"
    ) is True


def test_validate_mismatching_reference_allele(reference_genome):
    assert reference_genome.validate_reference_allele(
        "chr1", 1, "CCC"
    ) is False


def test_validate_missing_reference_allele(reference_genome):
    with pytest.raises(ValueError, match="cannot be empty"):
        reference_genome.validate_reference_allele("chr1", 1, ".")
