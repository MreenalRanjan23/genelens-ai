
import math
from dataclasses import dataclass
from pathlib import Path


@dataclass
class VariantRecord:
    """Represents one genetic variant from a VCF file."""

    chromosome: str
    position: int
    variant_id: str
    reference: str
    alternate: list[str]
    quality: float | None
    filter_status: list[str]
    info: dict[str, str | bool]
    genotypes: dict[str, dict[str, str]]


@dataclass
class VCFDocument:
    """Represents the complete contents of a VCF file."""

    file_format: str
    reference_genome: str | None
    sample_names: list[str]
    variants: list[VariantRecord]


def _parse_info(info_field: str) -> dict[str, str | bool]:
    """Convert the VCF INFO field into a Python dictionary."""

    if info_field == ".":
        return {}

    info = {}

    for item in info_field.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
        else:
            info[item] = True

    return info


def _parse_sample(format_field: str, sample_field: str) -> dict[str, str]:
    """Map sample values to their corresponding FORMAT keys."""

    if format_field == "." or sample_field == ".":
        return {}

    keys = format_field.split(":")
    values = sample_field.split(":")

    if len(keys) != len(values):
        raise ValueError(
            "FORMAT and sample fields have different lengths."
        )

    if len(keys) != len(set(keys)):
        raise ValueError("Duplicate FORMAT keys found.")

    return dict(zip(keys, values))


def parse_vcf(file_path: str | Path) -> VCFDocument:
    """Read a VCF file and convert its records into Python objects."""

    file_format = ""
    reference_genome = None
    sample_names = []
    variants = []
    column_header_found = False

    with Path(file_path).open("r", encoding="utf-8") as file:

        for line_number, raw_line in enumerate(file, start=1):

            line = raw_line.rstrip("\r\n")

            if not line:
                continue

            # Process VCF metadata headers
            if line.startswith("##"):

                if line.startswith("##fileformat="):
                    file_format = line.split("=", 1)[1]

                elif line.startswith("##reference="):
                    reference_genome = line.split("=", 1)[1]

                continue

            # Process the main column header
            if line.startswith("#CHROM"):

                columns = line.split("\t")

                required_columns = [
                    "#CHROM",
                    "POS",
                    "ID",
                    "REF",
                    "ALT",
                    "QUAL",
                    "FILTER",
                    "INFO",
                ]

                if columns[:8] != required_columns:
                    raise ValueError(
                        f"Invalid VCF column header at line {line_number}."
                    )

                if len(columns) == 9:
                    raise ValueError(
                        "FORMAT column must be accompanied "
                        "by at least one sample."
                    )

                if len(columns) > 8 and columns[8] != "FORMAT":
                    raise ValueError(
                        f"Expected FORMAT column at line {line_number}."
                    )

                sample_names = columns[9:]

                if len(sample_names) != len(set(sample_names)):
                    raise ValueError("Duplicate sample names in VCF header.")

                if any(not name for name in sample_names):
                    raise ValueError("Empty sample name in VCF header.")

                column_header_found = True
                continue

            # Skip other comment lines
            if line.startswith("#"):
                continue

            if not column_header_found:
                raise ValueError("VCF column header is missing.")

            fields = line.split("\t")

            # Validate the number of columns
            expected_columns = 8 + (
                1 + len(sample_names) if sample_names else 0
            )

            if len(fields) != expected_columns:
                raise ValueError(
                    f"Incorrect number of columns at line {line_number}. "
                    f"Expected {expected_columns}, got {len(fields)}."
                )

            chromosome, position, variant_id, ref, alt, qual, filt, info = (
                fields[:8]
            )

            # Validate required fields
            if not chromosome or not ref or not alt:
                raise ValueError(
                    f"Missing required variant field at line {line_number}."
                )

            # Validate genomic position
            try:
                position = int(position)

            except ValueError:
                raise ValueError(
                    f"Invalid position at line {line_number}: {position}"
                ) from None

            if position <= 0:
                raise ValueError(
                    f"Position must be positive at line {line_number}."
                )

            # Validate quality score
            try:
                quality = None if qual == "." else float(qual)

            except ValueError:
                raise ValueError(
                    f"Invalid quality score at line {line_number}: {qual}"
                ) from None

            if quality is not None and (
                not math.isfinite(quality) or quality < 0
            ):
                raise ValueError(
                    f"Invalid quality score at line {line_number}: {qual}"
                )

            # Extract genotype information
            format_field = fields[8] if sample_names else "."
            sample_fields = fields[9:] if sample_names else []

            genotypes = {
                sample_name: _parse_sample(format_field, sample_field)
                for sample_name, sample_field in zip(
                    sample_names, sample_fields
                )
            }

            # Create and store the variant record
            variants.append(
                VariantRecord(
                    chromosome=chromosome,
                    position=position,
                    variant_id=variant_id,
                    reference=ref,
                    alternate=alt.split(","),
                    quality=quality,
                    filter_status=[] if filt == "." else filt.split(";"),
                    info=_parse_info(info),
                    genotypes=genotypes,
                )
            )

    # Ensure that the main column header exists
    if not column_header_found:
        raise ValueError("VCF column header is missing.")

    if not file_format:
        raise ValueError("VCF file format declaration is missing.")

    return VCFDocument(
        file_format=file_format,
        reference_genome=reference_genome,
        sample_names=sample_names,
        variants=variants,
    )
