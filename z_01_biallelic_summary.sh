#!/usr/bin/env bash
# Stage 01: summarize biallelic SNP filtering and VCF-to-BCF conversion.
# Interface: SPECIES JOBS_TSV TMP_DIR SUMMARY_DIR
# JOBS_TSV header: input_bcf<TAB>threshold<TAB>output_bcf (input may be VCF).

set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/z_00_pipeline_config.sh"
source "$SCRIPT_DIR/$FUNCTIONS_SCRIPT"

if (( $# != 4 )); then
    printf 'Usage: bash %s SPECIES JOBS_TSV TMP_DIR SUMMARY_DIR\n' "$(basename "$0")" >&2
    exit 2
fi

SPECIES="$1"
JOBS_TSV="$2"
TMP_DIR="$3"
SUMMARY_DIR="$4"

mkdir -p "$TMP_DIR" "$SUMMARY_DIR"
WORK_DIR=$(mktemp -d "$TMP_DIR/bi_summary.XXXXXXXX")
trap 'rm -rf -- "$WORK_DIR"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

SUMMARY_FILE="$SUMMARY_DIR/y_01_biallelic.summary.txt"
STATISTICS_FILE="$SUMMARY_DIR/y_01_biallelic.statistics.tsv"

# Stage 01 has one input/output pair and an empty threshold. Parse using
# explicit tab removal because Bash read collapses adjacent tab delimiters.
mapfile -t jobs < "$JOBS_TSV"
if (( ${#jobs[@]} != 2 )) || [[ "${jobs[0]}" != $'input_bcf\tthreshold\toutput_bcf' ]]; then
    pipeline_error 'Stage 01 requires a header and exactly one job row.'
    exit 1
fi
row=${jobs[1]}
INPUT_FILE=${row%%$'\t'*}
rest=${row#*$'\t'}
THRESHOLD=${rest%%$'\t'*}
OUTPUT_BCF=${rest#*$'\t'}
if [[ "$row" != *$'\t\t'* || -z "$INPUT_FILE" || -z "$OUTPUT_BCF" || "$OUTPUT_BCF" == *$'\t'* ]]; then
    pipeline_error 'Invalid Stage 01 job row.'
    exit 1
fi
validate_threshold bi "$THRESHOLD"
[[ -s "$INPUT_FILE" ]] || { pipeline_error "Missing input: $INPUT_FILE"; exit 1; }
validate_bcf "$OUTPUT_BCF" || { pipeline_error "Invalid output BCF: $OUTPUT_BCF"; exit 1; }

# Exact genotype-cell counts from simplified BCFtools GT queries. The same
# missingness definition is used for both files, including partial GT calls.
# No GQ/DP extraction or individual-level report is needed at this stage.
printf 'Summarizing Stage 01: %s -> %s\n' "${INPUT_FILE##*/}" "${OUTPUT_BCF##*/}"
extract_genotype_stats "$INPUT_FILE" "$WORK_DIR/input" GT
extract_genotype_stats "$OUTPUT_BCF" "$WORK_DIR/output" GT

input_stats=$(aggregate_sample_counts "$WORK_DIR/input.samples.tsv")
output_stats=$(aggregate_sample_counts "$WORK_DIR/output.samples.tsv")
IFS=$'\t' read -r in_sites in_ind in_cells in_called in_missing in_fmiss <<< "$input_stats"
IFS=$'\t' read -r out_sites out_ind out_cells out_called out_missing out_fmiss <<< "$output_stats"

# Site-only filtering must preserve sample identities/order and cannot add
# variant records, called cells or missing cells. Check counts against CSI.
if ! cmp -s <(cut -f1 "$WORK_DIR/input.samples.tsv") <(cut -f1 "$WORK_DIR/output.samples.tsv"); then
    pipeline_error 'Stage 01 changed sample identities or order.'
    exit 1
fi
indexed_sites=$(count_sites "$OUTPUT_BCF")
if (( in_sites == 0 || out_sites == 0 || in_ind != out_ind || out_sites > in_sites ||
      out_called > in_called || out_missing > in_missing || out_sites != indexed_sites )); then
    pipeline_error 'Stage 01 produced inconsistent or empty dataset counts.'
    exit 1
fi

# Calculate percentages from integer counts, not rounded F_MISS values.
percentage() {
    LC_ALL=C awk -v n="$1" -v d="$2" 'BEGIN {if(d>0) printf "%.6f",100*n/d; else print "NA"}'
}

removed_sites=$((in_sites-out_sites))
removed_cells=$((in_cells-out_cells))
removed_called=$((in_called-out_called))
removed_missing=$((in_missing-out_missing))
site_retention=$(percentage "$out_sites" "$in_sites")
site_removed_pct=$(percentage "$removed_sites" "$in_sites")
called_retention=$(percentage "$out_called" "$in_called")
in_missing_pct=$(percentage "$in_missing" "$in_cells")
out_missing_pct=$(percentage "$out_missing" "$out_cells")

# One row per Stage 01 input/output pair, with unambiguous numeric columns.
header=(
    species input_vcf output_bcf
    input_variant_records input_individuals input_genotype_cells
    input_called_genotypes input_missing_genotypes input_missing_genotype_pct
    output_variant_records output_individuals output_genotype_cells
    output_called_genotypes output_missing_genotypes output_missing_genotype_pct
    records_removed records_removed_pct record_retention_pct
    genotype_cells_removed called_genotypes_removed missing_genotypes_removed
    called_genotype_retention_pct
)
values=(
    "$SPECIES" "${INPUT_FILE##*/}" "${OUTPUT_BCF##*/}"
    "$in_sites" "$in_ind" "$in_cells" "$in_called" "$in_missing" "$in_missing_pct"
    "$out_sites" "$out_ind" "$out_cells" "$out_called" "$out_missing" "$out_missing_pct"
    "$removed_sites" "$site_removed_pct" "$site_retention"
    "$removed_cells" "$removed_called" "$removed_missing" "$called_retention"
)
(
    IFS=$'\t'
    printf '%s\n' "${header[*]}" "${values[*]}"
) > "$WORK_DIR/statistics.tsv"

{
    printf '%s — STAGE 01: BIALLELIC SNP FILTER\n' "$SPECIES"
    printf '%s\n' '======================================================================='
    printf 'Filters: bcftools view -m2 -M2 -v snps -f PASS -Ob\n'
    printf 'Input VCF:  %s\nOutput BCF: %s\n' "${INPUT_FILE##*/}" "${OUTPUT_BCF##*/}"
    printf 'Missingness: fully or partially missing GT counts as one missing cell.\n'
    printf '\n%-31s %17s %17s\n' 'DATASET STATISTICS' 'Before' 'After'
    printf '%-31s %17s %17s\n' \
        'Variant records' "$in_sites" "$out_sites" \
        'Individuals' "$in_ind" "$out_ind" \
        'Genotype cells' "$in_cells" "$out_cells" \
        'Called genotype cells' "$in_called" "$out_called" \
        'Missing genotype cells' "$in_missing" "$out_missing" \
        'Genotype missingness (%)' "$in_missing_pct" "$out_missing_pct"
    printf '\nDATA RETENTION\n'
    printf '  Variant records removed:       %s (%s%%)\n' "$removed_sites" "$site_removed_pct"
    printf '  Variant records retained:      %s%%\n' "$site_retention"
    printf '  Genotype cells removed:        %s\n' "$removed_cells"
    printf '  Called genotype cells removed: %s\n' "$removed_called"
    printf '  Missing genotype cells removed: %s\n' "$removed_missing"
    printf '  Called genotype retention (%%): %s\n' "$called_retention"
    printf '\nMachine-readable statistics: %s\n' "${STATISTICS_FILE##*/}"
    printf '\nRESULTS (tab-delimited):\n'
    cat "$WORK_DIR/statistics.tsv"
} > "$WORK_DIR/summary.txt"

mv -f -- "$WORK_DIR/statistics.tsv" "$STATISTICS_FILE"
mv -f -- "$WORK_DIR/summary.txt" "$SUMMARY_FILE"
printf 'Summary written:    %s\nStatistics written: %s\n' "$SUMMARY_FILE" "$STATISTICS_FILE"
