
from pathlib import Path

from Bio import SeqIO


class ReferenceGenome:
    """Load and query reference genome sequences from a FASTA file."""

    def __init__(self, fasta_path: str | Path):
        self.fasta_path = Path(fasta_path)

        if not self.fasta_path.exists():
            raise FileNotFoundError(
                f"Reference FASTA file not found: {self.fasta_path}"
            )

        self.sequences = {}

        for record in SeqIO.parse(self.fasta_path, "fasta"):
            chromosome = record.id

            if chromosome in self.sequences:
                raise ValueError(
                    f"Duplicate chromosome identifier: {chromosome}"
                )

            self.sequences[chromosome] = str(record.seq).upper()

        if not self.sequences:
            raise ValueError("No sequences found in FASTA file.")

    def get_chromosomes(self) -> list[str]:
        """Return all chromosome identifiers."""
        return list(self.sequences.keys())

    def get_sequence(
        self,
        chromosome: str,
        start: int,
        end: int,
    ) -> str:
        """
        Retrieve a sequence using 1-based, inclusive coordinates.
        """

        if chromosome not in self.sequences:
            raise ValueError(
                f"Chromosome not found in reference: {chromosome}"
            )

        if start <= 0 or end <= 0:
            raise ValueError("Genomic coordinates must be positive.")

        if end < start:
            raise ValueError("End coordinate cannot be before start.")

        sequence = self.sequences[chromosome]

        if end > len(sequence):
            raise ValueError(
                "Requested region extends beyond chromosome length."
            )

        return sequence[start - 1:end]

    def validate_reference_allele(
        self,
        chromosome: str,
        position: int,
        reference_allele: str,
    ) -> bool:
        """Check whether a variant's REF allele matches the genome."""

        if not reference_allele or reference_allele == ".":
            raise ValueError("Reference allele cannot be empty or missing.")

        observed = self.get_sequence(
            chromosome,
            position,
            position + len(reference_allele) - 1,
        )

        return observed == reference_allele.upper()
