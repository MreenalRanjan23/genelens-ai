
from genelens.ingestion.vcf_parser import parse_vcf

vcf_path = "tests/fixtures/synthetic_variants.vcf"

document = parse_vcf(vcf_path)

print("File format:", document.file_format)
print("Reference genome:", document.reference_genome)
print("Samples:", document.sample_names)
print("Number of variants:", len(document.variants))

print("\nFirst variant:")
print(document.variants[0])
