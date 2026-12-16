#!/usr/bin/env bash
# Stage 02: mask genotype calls below the minimum GQ; refresh INFO tags.
# Child interface: INPUT_BCF THRESHOLD OUTPUT_BCF.

set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/z_00_pipeline_config.sh"
source "$SCRIPT_DIR/$FUNCTIONS_SCRIPT"

if (( $# != 3 )); then
    printf 'Usage: bash %s INPUT_BCF THRESHOLD OUTPUT_BCF\n' "$(basename "$0")" >&2
    exit 2
fi

INPUT_BCF="$1"
THRESHOLD="$2"
OUTPUT_BCF="$3"

validate_threshold gq "$THRESHOLD"
THRESHOLD=$(threshold_token gq "$THRESHOLD")

# Single | and &: evaluate conditions within each individual genotype.
# Only GT is masked; retain GQ, DP and other evidence for downstream use.
filter_gq() {
    bcftools +setGT "$INPUT_BCF" -Ou -- \
        -t q -n . \
        -i "GT!=\"mis\" & (FMT/GQ<${THRESHOLD} | FMT/GQ=\".\")" |
        bcftools +fill-tags -Ob -- -t AC,AN,AF,MAF,NS,F_MISSING
}

# Publish only after successful filtering, indexing and validation.
write_bcf "$OUTPUT_BCF" filter_gq
