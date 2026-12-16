#!/usr/bin/env bash
# Stage 02: summarize genotype-quality masking, using native candidate statistics.
# Interface: SPECIES JOBS_TSV TMP_DIR SUMMARY_DIR
# Job table: input_bcf<TAB>threshold<TAB>output_bcf (header included).

set -euo pipefail
export LC_ALL=C
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/z_00_pipeline_config.sh"
source "$SCRIPT_DIR/$FUNCTIONS_SCRIPT"

if (( $# != 4 )); then
    printf 'Usage: bash %s SPECIES JOBS_TSV TMP_DIR SUMMARY_DIR\n' "$(basename "$0")" >&2
    exit 2
fi
SPECIES="$1"; JOBS_TSV="$2"; TMP_DIR="$3"; SUMMARY_DIR="$4"
fail() { pipeline_error "$*"; exit 1; }
mkdir -p "$TMP_DIR" "$SUMMARY_DIR"
WORK_DIR=$(mktemp -d "$TMP_DIR/gq_summary.XXXXXXXX")
trap 'rm -rf -- "$WORK_DIR"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

SUMMARY_FILE="$SUMMARY_DIR/y_02_gq.summary.txt"
BASELINE_FILE="$SUMMARY_DIR/y_02_gq.baseline_statistics.tsv"
CANDIDATE_FILE="$SUMMARY_DIR/y_02_gq.candidate_statistics.tsv"

# Read parent jobs and assign each distinct input a private baseline prefix.
declare -A input_id=() seen_output=()
inputs=(); job_input=(); job_q=(); job_output=()
{
    IFS= read -r header || fail 'Empty GQ job table.'
    [[ "$header" == $'input_bcf\tthreshold\toutput_bcf' ]] || fail 'Invalid GQ job-table header.'
    while IFS= read -r row || [[ -n "$row" ]]; do
        [[ "$row" == *$'\t'*$'\t'* ]] || fail 'Malformed GQ job row.'
        input=${row%%$'\t'*}; rest=${row#*$'\t'}
        q=${rest%%$'\t'*}; output=${rest#*$'\t'}
        [[ -n "$input" && -n "$output" && "$output" != *$'\t'* ]] || fail 'Malformed GQ job row.'
        q=$(threshold_token gq "$q") || fail "Invalid GQ threshold: $q"
        [[ -s "$input" ]] || fail "Missing input: $input"
        [[ ! -v 'seen_output[$output]' ]] || fail "Duplicate candidate: $output"
        seen_output[$output]=1
        if [[ ! -v 'input_id[$input]' ]]; then
            input_id[$input]=${#inputs[@]}; inputs+=("$input")
        fi
        job_input+=("${input_id[$input]}"); job_q+=("$q"); job_output+=("$output")
    done
} < "$JOBS_TSV"
(( ${#job_output[@]} > 0 )) || fail 'No GQ jobs listed.'

percentage() { awk -v n="$1" -v d="$2" 'BEGIN{if(d>0)printf "%.6f",100*n/d;else print "NA"}'; }
# Use configured candidates for advisory elbow, even in a preselected run.
grid_text=$(expand_range "${CANDIDATE_RANGE[gq]}") || fail 'Invalid GQ candidate range.'
mapfile -t grid <<< "$grid_text"
for i in "${!grid[@]}"; do grid[$i]=$(threshold_token gq "${grid[$i]}") || fail 'Noninteger GQ candidate.'; done

printf 'input_bcf\trecords\tindividuals\tgenotype_cells\tcalled_genotypes\tmissing_genotypes\tgenotype_missing_pct\tcalled_missing_gq\tnumeric_gq_count\tgq_min\tgq_median\tgq_mean\tgq_max\n' > "$WORK_DIR/baseline.tsv"
printf 'input_bcf\tthreshold\toutput_bcf\tbaseline_called_genotypes\toutput_records\toutput_individuals\toutput_genotype_cells\toutput_called_genotypes\toutput_missing_genotypes\tnewly_masked\tnewly_masked_pct\tmean_gt_missing_pct\tnominal_gq_error_pct\texpected_newly_masked\tcount_method\n' > "$WORK_DIR/candidates.tsv"

# One exact GT/GQ query per incoming BCF. The shared extractor excludes any GT
# containing a missing allele and records absent GQ among fully called GTs.
for i in "${!inputs[@]}"; do
    input=${inputs[i]}; p="$WORK_DIR/input.$i"
    printf 'Extracting baseline GT/GQ: %s\n' "${input##*/}"
    extract_genotype_stats "$input" "$p" GQ
    aggregate_sample_counts "$p.samples.tsv" > "$p.counts"
    IFS=$'\t' read -r sites ind cells called missing fmiss < "$p.counts"
    (( sites > 0 && ind > 0 )) || fail "Empty baseline: $input"
    pool_distribution "$p.gq.tsv" > "$p.dist"
    read -r numeric absent < <(awk -F '\t' 'NR>1{n+=$10;m+=$11}END{printf "%.0f %.0f\n",n,m}' "$p.samples.tsv")
    dist_n=$(awk '{n+=$2}END{printf "%.0f\n",n}' "$p.dist")
    (( numeric + absent == called && dist_n == numeric )) || fail "Inconsistent baseline GQ counts: $input"
    printf '%s\n' "$absent" > "$p.absent"
    qmin=NA; qmax=NA
    if (( numeric > 0 )); then
        qmin=$(head -n1 "$p.dist" | cut -f1); qmax=$(tail -n1 "$p.dist" | cut -f1)
    fi
    qmedian=$(weighted_median "$p.dist"); qmean=$(weighted_mean "$p.dist")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${input##*/}" "$sites" "$ind" "$cells" "$called" "$missing" "$(percentage "$missing" "$cells")" \
        "$absent" "$numeric" "$qmin" "$qmedian" "$qmean" "$qmax" >> "$WORK_DIR/baseline.tsv"
    # Include empty integer GQ bins; compare all branches on a common axis.
    hi=0; [[ "$qmax" == NA ]] || hi=$qmax
    integer_histogram "$p.dist" 0 "$hi" > "$p.hist"
    masking_curve "$p.dist" "${grid[0]}" "${grid[-1]}" "$absent" > "$p.curve"
    awk -v grid="${grid[*]}" 'BEGIN{n=split(grid,a," ");for(i=1;i<=n;i++)want[a[i]]=1} $1 in want' "$p.curve" > "$p.elbow_curve"
    calculate_elbow "$p.elbow_curve" convex > "$p.elbow"
done

# Native PSC counts are much faster than re-querying GT/GQ for each output.
# Validate aggregate counts against the exact baseline histogram. If the native
# counting convention differs (e.g. partial GT), fall back to exact GT counts.
# This also catches a masking command that does not implement the expected rule.
for j in "${!job_output[@]}"; do
    i=${job_input[j]}; q=${job_q[j]}; output=${job_output[j]}; input=${inputs[i]}
    p="$WORK_DIR/input.$i"; c="$WORK_DIR/candidate.$j"
    IFS=$'\t' read -r sites ind cells called missing fmiss < "$p.counts"
    validate_bcf "$output" || fail "Invalid candidate BCF: $output"
    [[ $(count_sites "$output") == "$sites" ]] || fail "GQ changed record count: $output"
    bcftools query -l "$output" > "$c.names"
    tail -n +2 "$p.samples.tsv" | cut -f1 > "$c.expected_names"
    cmp -s "$c.names" "$c.expected_names" || fail "GQ changed sample identities/order: $output"
    absent=$(<"$p.absent")
    expected=$(awk -v q="$q" -v a="$absent" '$1<q{a+=$2}END{printf "%.0f\n",a}' "$p.dist")
    printf 'Extracting candidate statistics: %s\n' "${output##*/}"
    extract_native_stats "$output" "$c.native"
    method=native_PSC
    stats=''
    if native_sample_counts "$c.native" "$sites" > "$c.samples.tsv" &&
       cmp -s <(tail -n +2 "$c.samples.tsv" | cut -f1 | sort) <(sort "$c.names"); then
        stats=$(aggregate_sample_counts "$c.samples.tsv") || stats=''
    fi
    if [[ -n "$stats" ]]; then
        IFS=$'\t' read -r os oi oc ocalled om ofmiss <<< "$stats"
    fi
    if [[ -z "$stats" ]] || (( os != sites || oi != ind || oc != cells || ocalled != called-expected || om != missing+expected )); then
        printf 'Native counts require exact GT verification: %s\n' "${output##*/}"
        method=exact_GT
        extract_genotype_stats "$output" "$c.exact" GT
        stats=$(aggregate_sample_counts "$c.exact.samples.tsv")
        IFS=$'\t' read -r os oi oc ocalled om ofmiss <<< "$stats"
    fi
    (( os == sites && oi == ind && oc == cells && ocalled == called-expected && om == missing+expected )) ||
        fail "GQ masking count disagrees with baseline histogram: $output (expected $expected newly masked; observed $((called-ocalled)))"
    masked=$((called-ocalled)); masked_pct=$(percentage "$masked" "$called")
    missing_pct=$(percentage "$om" "$oc"); error_pct=$(nominal_gq_error "$q")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${input##*/}" "$q" "${output##*/}" "$called" "$os" "$oi" "$oc" "$ocalled" "$om" \
        "$masked" "$masked_pct" "$missing_pct" "$error_pct" "$expected" "$method" >> "$WORK_DIR/candidates.tsv"
    printf '%s\t%s\n' "$q" "$masked_pct" >> "$p.masked"
    printf '%s\t%s\n' "$q" "$missing_pct" >> "$p.missing"
    printf '%s\tGQ %s / %s\t%s\n' "$q" "$q" "${input##*/}" "$masked_pct" >> "$WORK_DIR/comparison"
done

# Shared scales across branches; candidate rows are sorted by threshold.
hist_files=(); masked_files=(); missing_files=()
for i in "${!inputs[@]}"; do
    p="$WORK_DIR/input.$i"
    for tag in masked missing; do sort -t $'\t' -k1,1nr -o "$p.$tag" "$p.$tag"; done
    hist_files+=("$p.hist"); masked_files+=("$p.masked"); missing_files+=("$p.missing")
done
hist_axis=$(calculate_axis_max "${hist_files[@]}")
masked_axis=$(calculate_axis_max "${masked_files[@]}")
missing_axis=$(calculate_axis_max "${missing_files[@]}")
sort -t $'\t' -k1,1nr -k2,2 "$WORK_DIR/comparison" | cut -f2- > "$WORK_DIR/comparison.plot"

{
    printf '%s — STAGE 02: GENOTYPE QUALITY FILTER\n' "$SPECIES"
    printf '%s\n' '======================================================================='
    printf 'Input branches: %s\nCandidate jobs: %s\n' "${#inputs[@]}" "${#job_output[@]}"
    printf 'GT with GQ below the threshold or absent GQ is masked; equality is retained.\n'
    printf 'Missingness includes any GT containing a missing allele.\n'
    printf 'Masked%% = newly masked / incoming called GT; MeanGTMiss%% = missing / all cells.\n'
    plot_section_header 'INCOMING BRANCH TOTALS (summed; shared samples may be counted repeatedly)'
    awk -F '\t' 'NR>1{s+=$2;i+=$3;t+=$4;c+=$5;m+=$6;a+=$8;n+=$9}END{
        printf "  SNP records: %.0f\n  Individuals across branches: %.0f\n  Genotype cells: %.0f\n  Called genotype cells: %.0f\n  Missing genotype cells before GQ: %.0f\n  Called genotypes with missing GQ values: %.0f\n  Numeric GQ observations: %.0f\n",s,i,t,c,m,a,n;
        printf "  Mean genotype missingness: %.6f%%\n",100*m/t}' "$WORK_DIR/baseline.tsv"
    for i in "${!inputs[@]}"; do
        input=${inputs[i]}; p="$WORK_DIR/input.$i"
        plot_section_header "INPUT BCF: ${input##*/}"
        awk -F '\t' -v row="$((i+2))" 'NR==row{printf "  SNPs: %s | Individuals: %s | Called GT: %s | Missing GT: %s (%s%%)\n  Numeric GQ: %s | Absent GQ in called GT: %s\n  GQ min: %s | Median: %s | Mean: %s | Max: %s\n",$2,$3,$5,$6,$7,$9,$8,$10,$11,$12,$13}' "$WORK_DIR/baseline.tsv"
        printf '\nGQ DISTRIBUTION (called GT only; number of observations)\n'
        plot_histogram "$p.hist" "$hist_axis" "$PLOT_WIDTH" 3
        printf '\nNEWLY MASKED GENOTYPES (%% of incoming called GT)\n'
        plot_candidate_bars "$p.masked" "$masked_axis" "$PLOT_WIDTH" 3
        printf '\nOVERALL GENOTYPE MISSINGNESS (%% of all genotype cells)\n'
        plot_candidate_bars "$p.missing" "$missing_axis" "$PLOT_WIDTH" 3
    done
    if (( ${#inputs[@]} > 1 )); then
        plot_section_header 'CROSS-BRANCH COMPARISON — NEWLY MASKED GENOTYPES (%)'
        plot_branch_comparison "$WORK_DIR/comparison.plot" "$masked_axis" "$PLOT_WIDTH"
    fi
    printf '\nBaseline TSV: %s\nCandidate TSV: %s\n' "${BASELINE_FILE##*/}" "${CANDIDATE_FILE##*/}"
    plot_section_header 'MATHEMATICAL RECOMMENDATIONS (advisory only)'
    printf 'Method: normalized endpoint-chord elbow of predicted masking percentages.\n'
    printf 'Configured GQ grid: %s\n' "${grid[*]}"
    printf 'Calculated from incoming GT/GQ distributions, even when only one candidate was run.\n'
    printf 'Nominal error is 100 * 10^(-GQ/10), not the observed error rate.\n'
    printf 'Input BCF\tCalculated\tNominalError%%\n'
    for i in "${!inputs[@]}"; do
        IFS=$'\t' read -r elbow distance < "$WORK_DIR/input.$i.elbow"
        error=NA
        # A flat/linear or wrong-curvature curve supplies no positive elbow evidence.
        if [[ "$elbow" != NA ]] && awk -v d="$distance" 'BEGIN{exit !(d>1e-12)}'; then
            error=$(nominal_gq_error "$elbow")
        else elbow=NA; fi
        printf '%s\t%s\t%s\n' "${inputs[i]##*/}" "$elbow" "$error"
    done
    printf '\nCANDIDATE RESULTS (tab-delimited):\n'
    printf 'BCF\tminGQ\tNewMasked\tMasked%%\tMeanGTMiss%%\tNominalError%%\n'
    awk -F '\t' 'BEGIN{OFS="\t"}NR>1{print $3,$2,$10,$11,$12,$13}' "$WORK_DIR/candidates.tsv"
} > "$WORK_DIR/summary.txt"

mv -f -- "$WORK_DIR/baseline.tsv" "$BASELINE_FILE"
mv -f -- "$WORK_DIR/candidates.tsv" "$CANDIDATE_FILE"
mv -f -- "$WORK_DIR/summary.txt" "$SUMMARY_FILE"
printf 'GQ summary written: %s\nBaseline statistics: %s\nCandidate statistics: %s\n' "$SUMMARY_FILE" "$BASELINE_FILE" "$CANDIDATE_FILE"
