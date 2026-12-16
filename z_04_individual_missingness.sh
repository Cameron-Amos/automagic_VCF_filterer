#!/usr/bin/env bash
# Stage 04: retain samples at or below maximum genotype missingness (%).
# Normal interface: INPUT_BCF THRESHOLD OUTPUT_BCF
# Parent preparation: --prepare INPUT_BCF; --count INPUT_BCF THRESHOLD
# The summary sources this file for the same counting/selection rules.
set -euo pipefail
export LC_ALL=C
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/z_00_pipeline_config.sh"
source "$SCRIPT_DIR/$FUNCTIONS_SCRIPT"

# A run-scoped directory supplied by the parent avoids repeated BCF scans.
# Standalone execution uses a private temporary directory instead.
imiss_init() {
    if [[ -z ${STAGE_CACHE_DIR:-} ]]; then
        mkdir -p "$TMP_DIR"
        STAGE_CACHE_DIR=$(mktemp -d "$TMP_DIR/imiss.XXXXXXXX")
        trap 'rm -rf -- "$STAGE_CACHE_DIR"' EXIT
    else
        mkdir -p "$STAGE_CACHE_DIR"
    fi
}

# Output: path to an input-order table with counts and extraction method.
# PSC in BCFtools/HTSlib 1.22 counts any missing allele as a missing GT.
# The shared parser checks totals; use exact GT extraction if it cannot
# account for every record or sample. Diploid biallelic SNPs are assumed.
imiss_prepare() (
    set -euo pipefail
    local input="$1" key table work sites method
    key=$(printf '%s' "$(realpath -- "$input")" | sha256sum | cut -d' ' -f1)
    table="$STAGE_CACHE_DIR/$key.tsv"
    exec 8>"$STAGE_CACHE_DIR/$key.lock"
    flock 8
    if [[ -s "$table" ]]; then printf '%s\n' "$table"; return; fi
    work=$(mktemp -d "$STAGE_CACHE_DIR/extract.XXXXXXXX")
    trap 'rm -rf -- "$work"' EXIT
    sites=$(count_sites "$input")
    (( sites > 0 )) || { pipeline_error "No records: $input"; return 1; }
    bcftools query -l "$input" > "$work/names"
    [[ -s "$work/names" ]] || { pipeline_error "No samples: $input"; return 1; }
    printf 'Extracting Stage 04 individual counts: %s\n' "${input##*/}" >&2
    method=native_PSC
    if ! extract_native_stats "$input" "$work/native" ||
       ! native_sample_counts "$work/native" "$sites" > "$work/counts" ||
       ! cmp -s <(tail -n +2 "$work/counts" | cut -f1 | sort) <(sort "$work/names"); then
        method=exact_GT
        printf 'Using exact GT counts: %s\n' "${input##*/}" >&2
        extract_genotype_stats "$input" "$work/exact" GT
        cp -- "$work/exact.samples.tsv" "$work/counts"
    fi
    # Normalize the counts, preserve input-header sample order and validate IDs.
    awk -F '\t' -v OFS='\t' -v n="$sites" -v method="$method" '
        NR==FNR {if(FNR>1){if($1 in c || $2!=n || $3+$4!=n || $3<0 || $4<0)bad=1;c[$1]=$3;m[$1]=$4;k++}next}
        FNR==1{print "INDV","N_SNP","N_CALLED","N_MISSING","F_MISS","COUNT_METHOD"}
        {if(!($1 in c)||seen[$1]++){bad=1;next}j++;printf "%s\t%.0f\t%.0f\t%.0f\t%.12g\t%s\n",$1,n,c[$1],m[$1],m[$1]/n,method}
        END{if(bad||j!=k||!j)exit 2}' "$work/counts" "$work/names" > "$work/table"
    mv -- "$work/table" "$table"
    printf '%s\n' "$table"
)

# Use integer counts rather than rounded displayed percentages. The small
# relative tolerance protects decimal equality from floating-point roundoff.
imiss_select() {
    local table="$1" threshold="$2"
    validate_threshold i_miss "$threshold" || return 1
    awk -F '\t' -v t="$threshold" 'NR>1 && 100*$4 <= t*$2 + 1e-12*(t*$2+1){print $1}' "$table"
}

imiss_main() {
    local table input threshold output keep
    imiss_init
    if [[ $# == 2 && $1 == --prepare ]]; then
        imiss_prepare "$2" > /dev/null
        return
    elif [[ $# == 3 && $1 == --count ]]; then
        table=$(imiss_prepare "$2")
        imiss_select "$table" "$3" | awk 'END{print NR+0}'
        return
    elif [[ $# != 3 ]]; then
        printf 'Usage: bash %s INPUT_BCF THRESHOLD OUTPUT_BCF\n' "$(basename "$0")" >&2
        return 2
    fi
    input="$1"; threshold="$2"; output="$3"
    validate_threshold i_miss "$threshold"
    table=$(imiss_prepare "$input")
    keep=$(mktemp "$STAGE_CACHE_DIR/keep.XXXXXXXX")
    # The parent owns the shared directory and removes it after the stage/run.
    imiss_select "$table" "$threshold" > "$keep"
    [[ -s "$keep" ]] || { pipeline_error "No samples retained at ${threshold}%: $input"; return 1; }
    filter_i_miss() {
        # No -a/-c/-C: retain all records and the original REF/ALT alleles.
        # Preserve FORMAT fields and refresh sample-dependent INFO tags.
        bcftools view -S "$keep" -Ou "$input" |
            bcftools +fill-tags -Ob -- -t AC,AN,AF,MAF,NS,F_MISSING
    }
    write_bcf "$output" filter_i_miss
    rm -f -- "$keep"
}

if [[ ${BASH_SOURCE[0]} == "$0" ]]; then imiss_main "$@"; fi
