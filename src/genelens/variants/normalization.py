
def classify_variant(reference: str, alternate: str) -> str:
    """
    Classify a variant based on its reference and alternate alleles.

    Handles simple SNVs, MNVs, insertions, deletions,
    and complex substitutions.
    """

    if not reference or not alternate:
        raise ValueError("Reference and alternate alleles cannot be empty.")

    if reference == "." or alternate == ".":
        return "UNKNOWN"

    if reference == alternate:
        return "NO_VARIANT"

    if len(reference) == 1 and len(alternate) == 1:
        return "SNV"

    if len(reference) == len(alternate):
        return "MNV"

    if len(reference) < len(alternate):
        return "INSERTION" if alternate.startswith(reference) else "COMPLEX"

    return "DELETION" if reference.startswith(alternate) else "COMPLEX"


def trim_common_alleles(
    position: int,
    reference: str,
    alternate: str,
) -> tuple[int, str, str]:
    """
    Remove common prefix and suffix bases from REF and ALT.

    Returns the updated position, reference allele,
    and alternate allele.

    This produces a minimal allele representation.
    It does not perform reference-aware left alignment
    or preserve VCF anchoring for indels.
    """

    if position <= 0:
        raise ValueError("Position must be positive.")

    if not reference or not alternate:
        raise ValueError("Reference and alternate alleles cannot be empty.")

    if reference == "." or alternate == ".":
        raise ValueError("Cannot trim missing alleles.")

    # Remove common suffixes while retaining at least one base.
    while (
        len(reference) > 1
        and len(alternate) > 1
        and reference[-1] == alternate[-1]
    ):
        reference = reference[:-1]
        alternate = alternate[:-1]

    # Remove common prefixes while retaining at least one base.
    while (
        len(reference) > 1
        and len(alternate) > 1
        and reference[0] == alternate[0]
    ):
        reference = reference[1:]
        alternate = alternate[1:]
        position += 1

    return position, reference, alternate


def get_reference_sequence(
    sequence: str,
    position: int,
    length: int,
) -> str:
    """
    Extract a reference sequence using 1-based genomic coordinates.

    Position represents the first base to extract.
    """

    if position <= 0:
        raise ValueError("Position must be positive.")

    if length <= 0:
        raise ValueError("Length must be positive.")

    if not sequence:
        raise ValueError("Reference sequence cannot be empty.")

    start_index = position - 1
    end_index = start_index + length

    if end_index > len(sequence):
        raise ValueError("Requested sequence extends beyond reference.")

    return sequence[start_index:end_index]


def left_align_variant(
    position: int,
    reference: str,
    alternate: str,
    reference_sequence: str,
) -> tuple[int, str, str]:
    """
    Left-align a simple insertion or deletion against a reference sequence.

    Coordinates are 1-based. The reference_sequence is assumed
    to start at genomic position 1.

    Searches for the leftmost equivalent VCF representation
    by comparing the resulting alternate haplotype.

    This educational implementation is intended for short
    reference sequences, not whole chromosomes.
    """

    if position <= 0:
        raise ValueError("Position must be positive.")

    if not reference or not alternate:
        raise ValueError("Alleles cannot be empty.")

    if reference == "." or alternate == ".":
        raise ValueError("Missing alleles cannot be normalized.")

    if not reference_sequence:
        raise ValueError("Reference sequence cannot be empty.")

    reference = reference.upper()
    alternate = alternate.upper()
    reference_sequence = reference_sequence.upper()

    if len(reference) == len(alternate):
        raise ValueError("Only insertions and deletions are supported.")

    # Convert the 1-based genomic position to a Python index.
    start = position - 1
    end = start + len(reference)

    if end > len(reference_sequence):
        raise ValueError("Variant extends beyond reference sequence.")

    # Verify that REF matches the supplied reference sequence.
    observed_reference = reference_sequence[start:end]

    if observed_reference != reference:
        raise ValueError(
            "REF allele does not match the reference sequence."
        )

    # Remove redundant common suffixes while retaining a VCF anchor.
    while (
        len(reference) > 1
        and len(alternate) > 1
        and reference[-1] == alternate[-1]
    ):
        reference = reference[:-1]
        alternate = alternate[:-1]

    # Remove redundant common prefixes while retaining a VCF anchor.
    while (
        len(reference) > 1
        and len(alternate) > 1
        and reference[0] == alternate[0]
    ):
        reference = reference[1:]
        alternate = alternate[1:]
        position += 1

    # Construct the alternate haplotype produced by the variant.
    start = position - 1
    end = start + len(reference)

    alternate_haplotype = (
        reference_sequence[:start]
        + alternate
        + reference_sequence[end:]
    )

    # Search for the leftmost equivalent representation.
    for candidate_start in range(start + 1):

        candidate_end = candidate_start + len(reference)
        candidate_alt_end = candidate_start + len(alternate)

        if candidate_end > len(reference_sequence):
            continue

        if candidate_alt_end > len(alternate_haplotype):
            continue

        candidate_reference = reference_sequence[
            candidate_start:candidate_end
        ]

        candidate_alternate = alternate_haplotype[
            candidate_start:candidate_alt_end
        ]

        # The first base must be retained as the VCF anchor.
        if candidate_reference[0] != candidate_alternate[0]:
            continue

        candidate_haplotype = (
            reference_sequence[:candidate_start]
            + candidate_alternate
            + reference_sequence[candidate_end:]
        )

        # Equivalent representations must produce the same haplotype.
        if candidate_haplotype == alternate_haplotype:
            return (
                candidate_start + 1,
                candidate_reference,
                candidate_alternate,
            )

    return position, reference, alternate
