
import pytest

from genelens.ingestion.vcf_parser import parse_vcf

VCF_PATH = "tests/fixtures/synthetic_variants.vcf"


def test_vcf_file_metadata():
    document = parse_vcf(VCF_PATH)

    assert document.file_format == "VCFv4.2"
    assert document.reference_genome == "GRCh38"
    assert document.sample_names == ["SAMPLE_001"]


def test_variant_count():
    document = parse_vcf(VCF_PATH)

    assert len(document.variants) == 3


def test_first_variant_details():
    document = parse_vcf(VCF_PATH)

    variant = document.variants[0]

    assert variant.chromosome == "1"
    assert variant.position == 1000
    assert variant.reference == "A"
    assert variant.alternate == ["G"]
    assert variant.quality == 60.0
    assert variant.filter_status == ["PASS"]


def test_genotype_parsing():
    document = parse_vcf(VCF_PATH)

    first_variant = document.variants[0]
    second_variant = document.variants[1]

    assert first_variant.genotypes["SAMPLE_001"]["GT"] == "0/1"
    assert second_variant.genotypes["SAMPLE_001"]["GT"] == "1/1"


def test_info_field_parsing():
    document = parse_vcf(VCF_PATH)

    variant = document.variants[0]

    assert variant.info == {"SYNTHETIC": True}


def test_filtered_variant():
    document = parse_vcf(VCF_PATH)

    third_variant = document.variants[2]

    assert third_variant.filter_status == ["q10"]


def test_invalid_column_count(tmp_path):
    malformed_vcf = tmp_path / "malformed.vcf"

    malformed_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1000\t.\tA\tG\t60\tPASS\n"
    )

    with pytest.raises(ValueError, match="Incorrect number of columns"):
        parse_vcf(malformed_vcf)

def test_invalid_zero_position(tmp_path):
    malformed_vcf = tmp_path / "zero_position.vcf"

    malformed_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t0\t.\tA\tG\t60\tPASS\t.\n"
    )

    with pytest.raises(ValueError, match="Position must be positive"):
        parse_vcf(malformed_vcf)


def test_invalid_quality(tmp_path):
    malformed_vcf = tmp_path / "invalid_quality.vcf"

    malformed_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1000\t.\tA\tG\tabc\tPASS\t.\n"
    )

    with pytest.raises(ValueError, match="Invalid quality score"):
        parse_vcf(malformed_vcf)


def test_invalid_header(tmp_path):
    malformed_vcf = tmp_path / "invalid_header.vcf"

    malformed_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOSITION\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )

    with pytest.raises(ValueError, match="Invalid VCF column header"):
        parse_vcf(malformed_vcf)


def test_missing_chromosome(tmp_path):
    malformed_vcf = tmp_path / "missing_chromosome.vcf"

    malformed_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "\t1000\t.\tA\tG\t60\tPASS\t.\n"
    )

    with pytest.raises(ValueError, match="Missing required variant field"):
        parse_vcf(malformed_vcf)
