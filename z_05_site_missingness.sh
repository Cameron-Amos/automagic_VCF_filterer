#!/usr/bin/env bash
# Stage 05: retain sites at or below maximum genotype missingness (%).
# Interfaces: INPUT_BCF THRESHOLD OUTPUT_BCF; --prepare INPUT_BCF;
#             --count INPUT_BCF THRESHOLD (one integer on stdout).
# The summary sources this file to share the exact threshold/count rules.
set -euo pipefail
export LC_ALL=C
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/z_00_pipeline_config.sh"
source "$SCRIPT_DIR/$FUNCTIONS_SCRIPT"

smiss_init() {
    if [[ -z ${STAGE_CACHE_DIR:-} ]]; then
        mkdir -p "$TMP_DIR"
        STAGE_CACHE_DIR=$(mktemp -d "$TMP_DIR/smiss.XXXXXXXX")
        trap 'rm -rf -- "$STAGE_CACHE_DIR"' EXIT
    else
        mkdir -p "$STAGE_CACHE_DIR"
    fi
}

# floor(threshold * N_IND / 100), using decimal digit multiplication to
# avoid rounding a threshold just below an integer boundary upward.
smiss_cutoff() {
    local n="$1" threshold="$2"
    validate_threshold s_miss "$threshold" || return 1
    awk -v n="$n" -v t="$threshold" 'BEGIN {
        if(n<1 || n!=int(n)) exit 2
        split(t,a,"."); d=a[1] a[2]; shift=length(a[2])+2
        carry=0; product=""
        for(i=length(d);i>=1;i--){v=substr(d,i,1)*n+carry;carry=int(v/10);product=(v-10*carry) product}
        product=sprintf("%.0f",carry) product
        q=(length(product)>shift ? substr(product,1,length(product)-shift)+0 : 0)
        if(q<0 || q>n)exit 2; printf "%.0f\n",q
    }'
}

# Return the path to a completed, run-scoped cache directory. The native
# query emits one row per record, never one row per genotype. The small
# missing-count histogram makes candidate counting independent of BCF size.
smiss_prepare() (
    set -euo pipefail
    local input="$1" key cache work sites ind
    key=$(printf '%s' "$(realpath -- "$input")" | sha256sum | cut -d' ' -f1)
    cache="$STAGE_CACHE_DIR/$key"
    exec 8>"$STAGE_CACHE_DIR/$key.lock"
    flock 8
    if [[ -s "$cache/sites.tsv" && -s "$cache/counts.tsv" && -s "$cache/meta.tsv" && -s "$cache/names" ]]; then
        printf '%s\n' "$cache"; return
    fi
    work=$(mktemp -d "$STAGE_CACHE_DIR/extract.XXXXXXXX")
    trap 'rm -rf -- "$work"' EXIT
    bcftools query -l "$input" > "$work/names"
    ind=$(awk 'END{print NR+0}' "$work/names")
    sites=$(count_sites "$input")
    (( ind>0 && sites>0 )) || { pipeline_error "No records or samples: $input"; return 1; }
    printf 'Extracting Stage 05 site counts: %s\n' "${input##*/}" >&2
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%N_PASS(GT="mis")\n' "$input" |
        awk -F '\t' -v n="$ind" -v sites="$sites" -v dist="$work/counts.tsv" -v meta="$work/meta.tsv" '
            BEGIN{OFS="\t";print "CHROM","POS","REF","ALT","N_IND","N_CALLED","N_MISSING","F_MISS"}
            {if(NF!=5 || $5!~/^[0-9]+$/ || $5>n){bad=1;exit 2}
             m=$5+0; f[m]++; missing+=m; k++;
             printf "%s\t%s\t%s\t%s\t%.0f\t%.0f\t%.0f\t%.12g\n",$1,$2,$3,$4,n,n-m,m,m/n}
            END{if(bad || k!=sites)exit 2;
                for(i=0;i<=n;i++)if(f[i])printf "%.0f\t%.0f\n",i,f[i] > dist;
                printf "%.0f\t%.0f\t%.0f\t%.0f\t%.0f\n",k,n,k*n,k*n-missing,missing > meta}' > "$work/sites.tsv"
    rm -rf -- "$cache"
    mv -- "$work" "$cache"
    printf '%s\n' "$cache"
)

# Output: retained SNPs, called cells and missing cells, tab-delimited.
smiss_retained() {
    local cache="$1" threshold="$2" sites ind cells called missing cutoff
    IFS=$'\t' read -r sites ind cells called missing < "$cache/meta.tsv" || return 1
    cutoff=$(smiss_cutoff "$ind" "$threshold") || return 1
    awk -v n="$ind" -v c="$cutoff" '$1<=c{s+=$2;m+=$1*$2}END{printf "%.0f\t%.0f\t%.0f\n",s,s*n-m,m}' "$cache/counts.tsv"
}

smiss_main() {
    local cache input threshold output sites ind cells called missing cutoff
    smiss_init
    if [[ $# == 2 && $1 == --prepare ]]; then
        smiss_prepare "$2" > /dev/null
        return
    elif [[ $# == 3 && $1 == --count ]]; then
        cache=$(smiss_prepare "$2")
        smiss_retained "$cache" "$3" | cut -f1
        return
    elif [[ $# != 3 ]]; then
        printf 'Usage: bash %s INPUT_BCF THRESHOLD OUTPUT_BCF\n' "$(basename "$0")" >&2
        return 2
    fi
    input="$1"; threshold="$2"; output="$3"
    validate_threshold s_miss "$threshold"
    cache=$(smiss_prepare "$input")
    IFS=$'\t' read -r sites ind cells called missing < "$cache/meta.tsv"
    cutoff=$(smiss_cutoff "$ind" "$threshold")
    [[ $(smiss_retained "$cache" "$threshold" | cut -f1) != 0 ]] || {
        pipeline_error "No sites retained at ${threshold}%: $input"; return 1;
    }
    # The GT expression is the same as preparation. No sample/GT changes,
    # so preserve the existing INFO tags rather than recalculate them.
    write_bcf "$output" bcftools view -i "N_PASS(GT=\"mis\")<=$cutoff" -Ob "$input"
}

if [[ ${BASH_SOURCE[0]} == "$0" ]]; then smiss_main "$@"; fi
