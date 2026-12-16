#!/usr/bin/env bash
# Stage 01: retain biallelic SNPs with FILTER=PASS and convert VCF to BCF.
# Child interface: INPUT_VCF THRESHOLD OUTPUT_BCF (threshold must be empty).

set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/z_00_pipeline_config.sh"
source "$SCRIPT_DIR/$FUNCTIONS_SCRIPT"

if (( $# != 3 )); then
    printf 'Usage: bash %s INPUT_VCF "" OUTPUT_BCF\n' "$(basename "$0")" >&2
    exit 2
fi

INPUT_FILE="$1"
THRESHOLD="$2"
OUTPUT_BCF="$3"

validate_threshold bi "$THRESHOLD"

# No QUAL threshold: Stacks may leave the site-level QUAL field missing.
# Do not mask genotypes, subset individuals, or apply frequency/depth filters.
# write_bcf handles temporary output, CSI indexing, validation and publication.
write_bcf "$OUTPUT_BCF" \
    bcftools view \
        -m2 -M2 \
        -v snps \
        -f PASS \
        -Ob \
        "$INPUT_FILE"
