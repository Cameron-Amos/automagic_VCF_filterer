#!/usr/bin/env bash
# Stage 03: summarize genotype-depth masking, using native candidate statistics.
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
WORK_DIR=$(mktemp -d "$TMP_DIR/dp_summary.XXXXXXXX")
trap 'rm -rf -- "$WORK_DIR"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

SUMMARY_FILE="$SUMMARY_DIR/y_03_min_dp.summary.txt"
BASELINE_FILE="$SUMMARY_DIR/y_03_min_dp.baseline_statistics.tsv"
CANDIDATE_FILE="$SUMMARY_DIR/y_03_min_dp.candidate_statistics.tsv"
DEPTH_FILE="$SUMMARY_DIR/y_03_min_dp.depth_distribution.tsv"
ZOOM_MAX=50

# Read parent jobs and assign each distinct input a private baseline prefix.
declare -A input_id=() seen_output=()
inputs=(); job_input=(); job_d=(); job_output=()
{
    IFS= read -r header || fail 'Empty DP job table.'
    [[ "$header" == $'input_bcf\tthreshold\toutput_bcf' ]] || fail 'Invalid DP job-table header.'
    while IFS= read -r row || [[ -n "$row" ]]; do
        [[ "$row" == *$'\t'*$'\t'* ]] || fail 'Malformed DP job row.'
        input=${row%%$'\t'*}; rest=${row#*$'\t'}
        d=${rest%%$'\t'*}; output=${rest#*$'\t'}
        [[ -n "$input" && -n "$output" && "$output" != *$'\t'* ]] || fail 'Malformed DP job row.'
        d=$(threshold_token min_dp "$d") || fail "Invalid DP threshold: $d"
        [[ -s "$input" ]] || fail "Missing input: $input"
        [[ ! -v 'seen_output[$output]' ]] || fail "Duplicate candidate: $output"
        seen_output[$output]=1
        if [[ ! -v 'input_id[$input]' ]]; then
            input_id[$input]=${#inputs[@]}; inputs+=("$input")
        fi
        job_input+=("${input_id[$input]}"); job_d+=("$d"); job_output+=("$output")
    done
} < "$JOBS_TSV"
(( ${#job_output[@]} > 0 )) || fail 'No DP jobs listed.'

percentage() { awk -v n="$1" -v d="$2" 'BEGIN{if(d>0)printf "%.6f",100*n/d;else print "NA"}'; }
# Use configured candidates for advisory elbow, even in a preselected run.
grid_text=$(expand_range "${CANDIDATE_RANGE[min_dp]}") || fail 'Invalid DP candidate range.'
mapfile -t grid <<< "$grid_text"
for i in "${!grid[@]}"; do grid[$i]=$(threshold_token min_dp "${grid[$i]}") || fail 'Noninteger DP candidate.'; done
# DP=0 means no reads: neither allele can be observed, so dropout is 100%.
# For positive depth use the shared diploid sampling model.
awk -v p="$DP_ALLELE_BALANCE" 'BEGIN{exit !(p ~ /^[0-9]+(\.[0-9]+)?$/ && p>=0 && p<=1)}' || fail 'DP_ALLELE_BALANCE must be between 0 and 1.'
dropout_pct() {
    if [[ "$1" == 0 ]]; then printf '100\n'; else allelic_dropout "$1" "$DP_ALLELE_BALANCE"; fi
}
# The theoretical elbow is independent of the input and uses each integer
# depth in the configured interval (not just the tested candidate grid).
# Zero depth is excluded from the positive-depth model.
lo=${grid[0]}; hi=${grid[-1]}
(( lo >= 1 )) || lo=1
printf 'NA\tNA\n' > "$WORK_DIR/dropout.elbow"
if (( hi >= lo )); then
    dropout_curve "$lo" "$hi" "$DP_ALLELE_BALANCE" > "$WORK_DIR/dropout.curve"
    calculate_elbow "$WORK_DIR/dropout.curve" convex > "$WORK_DIR/dropout.elbow"
fi
# A flat, linear or wrong-curvature curve has no positive elbow evidence.
positive_elbow() {
    local t distance
    IFS=$'\t' read -r t distance < "$1"
    if [[ "$t" != NA ]] && awk -v d="$distance" 'BEGIN{exit !(d>1e-12)}'; then
        printf '%s\n' "$t"
    else printf 'NA\n'; fi
}
theoretical=$(positive_elbow "$WORK_DIR/dropout.elbow")
theoretical_pct=NA
[[ "$theoretical" == NA ]] || theoretical_pct=$(dropout_pct "$theoretical")
max_depth=0

printf 'input_bcf\trecords\tindividuals\tgenotype_cells\tcalled_genotypes\tmissing_genotypes\tgenotype_missing_pct\tcalled_missing_dp\tnumeric_dp_count\tdp_min\tdp_median\tdp_mean\tdp_max\n' > "$WORK_DIR/baseline.tsv"
printf 'input_bcf\tthreshold\toutput_bcf\tbaseline_called_genotypes\toutput_records\toutput_individuals\toutput_genotype_cells\toutput_called_genotypes\toutput_missing_genotypes\tnewly_masked\tnewly_masked_pct\tmean_gt_missing_pct\ttheoretical_allelic_dropout_pct\texpected_newly_masked\tcount_method\n' > "$WORK_DIR/candidates.tsv"

# One exact GT/DP query per incoming BCF. The shared extractor excludes any GT
# containing a missing allele and records absent DP among fully called GTs.
for i in "${!inputs[@]}"; do
    input=${inputs[i]}; p="$WORK_DIR/input.$i"
    printf 'Extracting baseline GT/DP: %s\n' "${input##*/}"
    extract_genotype_stats "$input" "$p" DP
    aggregate_sample_counts "$p.samples.tsv" > "$p.counts"
    IFS=$'\t' read -r sites ind cells called missing fmiss < "$p.counts"
    (( sites > 0 && ind > 0 )) || fail "Empty baseline: $input"
    pool_distribution "$p.dp.tsv" > "$p.dist"
    read -r numeric absent < <(awk -F '\t' 'NR>1{n+=$13;m+=$14}END{printf "%.0f %.0f\n",n,m}' "$p.samples.tsv")
    dist_n=$(awk '{n+=$2}END{printf "%.0f\n",n}' "$p.dist")
    (( numeric + absent == called && dist_n == numeric )) || fail "Inconsistent baseline DP counts: $input"
    printf '%s\n' "$absent" > "$p.absent"
    dmin=NA; dmax=NA
    if (( numeric > 0 )); then
        dmin=$(head -n1 "$p.dist" | cut -f1); dmax=$(tail -n1 "$p.dist" | cut -f1)
    fi
    dmedian=$(weighted_median "$p.dist"); dmean=$(weighted_mean "$p.dist")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${input##*/}" "$sites" "$ind" "$cells" "$called" "$missing" "$(percentage "$missing" "$cells")" \
        "$absent" "$numeric" "$dmin" "$dmedian" "$dmean" "$dmax" >> "$WORK_DIR/baseline.tsv"
    # DP can have a long upper tail. Use common bins across all inputs later.
    if [[ "$dmax" != NA ]] && (( dmax > max_depth )); then max_depth=$dmax; fi
    masking_curve "$p.dist" "${grid[0]}" "${grid[-1]}" "$absent" > "$p.curve"
    awk -v grid="${grid[*]}" 'BEGIN{n=split(grid,a," ");for(i=1;i<=n;i++)want[a[i]]=1} $1 in want' "$p.curve" > "$p.elbow_curve"
    calculate_elbow "$p.elbow_curve" convex > "$p.elbow"
done

# Native PSC counts are much faster than re-querying GT/DP for each output.
# Validate aggregate counts against the exact baseline histogram. If the native
# counting convention differs (e.g. partial GT), fall back to exact GT counts.
# This also catches a masking command that does not implement the expected rule.
for j in "${!job_output[@]}"; do
    i=${job_input[j]}; d=${job_d[j]}; output=${job_output[j]}; input=${inputs[i]}
    p="$WORK_DIR/input.$i"; c="$WORK_DIR/candidate.$j"
    IFS=$'\t' read -r sites ind cells called missing fmiss < "$p.counts"
    validate_bcf "$output" || fail "Invalid candidate BCF: $output"
    [[ $(count_sites "$output") == "$sites" ]] || fail "DP changed record count: $output"
    bcftools query -l "$output" > "$c.names"
    tail -n +2 "$p.samples.tsv" | cut -f1 > "$c.expected_names"
    cmp -s "$c.names" "$c.expected_names" || fail "DP changed sample identities/order: $output"
    absent=$(<"$p.absent")
    expected=$(awk -v d="$d" -v a="$absent" '$1<d{a+=$2}END{printf "%.0f\n",a}' "$p.dist")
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
        fail "DP masking count disagrees with baseline histogram: $output (expected $expected newly masked; observed $((called-ocalled)))"
    masked=$((called-ocalled)); masked_pct=$(percentage "$masked" "$called")
    missing_pct=$(percentage "$om" "$oc"); dropout=$(dropout_pct "$d")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${input##*/}" "$d" "${output##*/}" "$called" "$os" "$oi" "$oc" "$ocalled" "$om" \
        "$masked" "$masked_pct" "$missing_pct" "$dropout" "$expected" "$method" >> "$WORK_DIR/candidates.tsv"
    printf '%s\t%s\n' "$d" "$masked_pct" >> "$p.masked"
    printf '%s\t%s\n' "$d" "$missing_pct" >> "$p.missing"
    printf '%s\tDP %s / %s\t%s\n' "$d" "$d" "${input##*/}" "$masked_pct" >> "$WORK_DIR/comparison"
done

# Use exact integer bins when practical; otherwise keep the full depth range
# in at most 100 equal-width bins. No tail clipping; calculations use exact DP.
bin_width=$(( (max_depth+100)/100 ))
hist_upper=$(( (max_depth/bin_width+1)*bin_width ))
# Shared scales across branches; candidate rows are sorted by threshold.
hist_files=(); zoom_files=(); masked_files=(); missing_files=()
for i in "${!inputs[@]}"; do
    p="$WORK_DIR/input.$i"
    if (( bin_width == 1 )); then
        integer_histogram "$p.dist" 0 "$max_depth" > "$p.hist"
    else
        bin_distribution "$p.dist" 0 "$hist_upper" "$bin_width" > "$p.hist"
    fi
    # Separate scale for low-depth detail; overflow is reported outside the plot.
    awk -v hi="$ZOOM_MAX" '$1<=hi' "$p.dist" > "$p.zoom.dist"
    integer_histogram "$p.zoom.dist" 0 "$ZOOM_MAX" > "$p.zoom.hist"
    awk -v hi="$ZOOM_MAX" '$1>hi{n+=$2}END{printf "%.0f\n",n}' "$p.dist" > "$p.overflow"
    zoom_files+=("$p.zoom.hist")
    for tag in masked missing; do sort -t $'\t' -k1,1nr -o "$p.$tag" "$p.$tag"; done
    hist_files+=("$p.hist"); masked_files+=("$p.masked"); missing_files+=("$p.missing")
done
hist_axis=$(calculate_axis_max "${hist_files[@]}")
zoom_axis=$(calculate_axis_max "${zoom_files[@]}")
# Exact frequencies: one column per incoming branch, zero for unobserved DP.
# Read existing pooled distributions only; no additional BCF traversal.
{
    printf 'DP'
    for input in "${inputs[@]}"; do printf '\t%s' "${input##*/}"; done
    printf '\n'
    dist_files=()
    for i in "${!inputs[@]}"; do dist_files+=("$WORK_DIR/input.$i.dist"); done
    awk -v hi="$max_depth" -v n="${#inputs[@]}" '
        BEGIN{OFS="\t";for(j=1;j<=n;j++)col[ARGV[j]]=j}
        {freq[col[FILENAME],$1]+=$2}
        END{for(d=0;d<=hi;d++){printf "%d",d;for(j=1;j<=n;j++)printf "\t%.0f",freq[j,d];printf "\n"}}' "${dist_files[@]}"
} > "$WORK_DIR/depth_distribution.tsv"
# Check exported totals for each branch, including empty distributions.
awk -F '\t' 'NR==FNR{if(FNR>1)expected[FNR-1]=$9;next}
    FNR==1{if(NF!=length(expected)+1)exit 1;next}
    {for(j=2;j<=NF;j++)total[j-1]+=$j}
    END{for(j in expected)if(total[j]+0!=expected[j]+0)exit 1}' \
    "$WORK_DIR/baseline.tsv" "$WORK_DIR/depth_distribution.tsv" || fail 'Depth frequency export totals disagree with baseline.' 
masked_axis=$(calculate_axis_max "${masked_files[@]}")
missing_axis=$(calculate_axis_max "${missing_files[@]}")
sort -t $'\t' -k1,1nr -k2,2 "$WORK_DIR/comparison" | cut -f2- > "$WORK_DIR/comparison.plot"

{
    printf '%s — STAGE 03: MINIMUM GENOTYPE DEPTH FILTER\n' "$SPECIES"
    printf '%s\n' '======================================================================='
    printf 'Input branches: %s\nCandidate jobs: %s\n' "${#inputs[@]}" "${#job_output[@]}"
    printf 'GT with DP below the threshold or absent DP is masked; equality is retained.\n'
    printf 'Missingness includes any GT containing a missing allele.\n'
    printf 'Masked%% = newly masked / incoming called GT; MeanGTMiss%% = missing / all cells.\n'
    plot_section_header 'INCOMING BRANCH TOTALS (summed; shared samples may be counted repeatedly)'
    awk -F '\t' 'NR>1{s+=$2;i+=$3;t+=$4;c+=$5;m+=$6;a+=$8;n+=$9}END{
        printf "  SNP records: %.0f\n  Individuals across branches: %.0f\n  Genotype cells: %.0f\n  Called genotype cells: %.0f\n  Missing genotype cells before DP: %.0f\n  Called genotypes with missing DP values: %.0f\n  Numeric DP observations: %.0f\n",s,i,t,c,m,a,n;
        printf "  Mean genotype missingness: %.6f%%\n",100*m/t}' "$WORK_DIR/baseline.tsv"
    for i in "${!inputs[@]}"; do
        input=${inputs[i]}; p="$WORK_DIR/input.$i"
        plot_section_header "INPUT BCF: ${input##*/}"
        awk -F '\t' -v row="$((i+2))" 'NR==row{printf "  SNPs: %s | Individuals: %s | Called GT: %s | Missing GT: %s (%s%%)\n  Numeric DP: %s | Absent DP in called GT: %s\n  DP min: %s | Median: %s | Mean: %s | Max: %s\n",$2,$3,$5,$6,$7,$9,$8,$10,$11,$12,$13}' "$WORK_DIR/baseline.tsv"
        printf '\nFULL GENOTYPE DEPTH DISTRIBUTION (called GT only; number of observations)\n'
        if (( bin_width > 1 )); then printf '  Bin width: %s reads; intervals are [lower, upper).\n' "$bin_width"; fi
        plot_histogram "$p.hist" "$hist_axis" "$PLOT_WIDTH" 3
        printf '\nGENOTYPE DEPTH DISTRIBUTION — ZOOMED (DP 0–%s; called GT only)\n' "$ZOOM_MAX"
        printf '  Bin width: 1 read; separate horizontal scale.\n'
        plot_histogram "$p.zoom.hist" "$zoom_axis" "$PLOT_WIDTH" 3
        printf '  Above DP%s (excluded from zoom scale): %s observations\n' "$ZOOM_MAX" "$(<"$p.overflow")"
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
    printf 'Exact depth frequency TSV: %s\n' "${DEPTH_FILE##*/}"
    plot_section_header 'MATHEMATICAL RECOMMENDATIONS (advisory only)'
    printf 'Empirical: normalized endpoint-chord elbow of predicted masking percentages.\n'
    printf 'Configured DP grid: %s\n' "${grid[*]}"
    printf 'Empirical calculations use incoming called GT only, even for a preselected run.\n'
    printf 'Theoretical: normalized endpoint-chord elbow of dropout probability at every integer depth in the configured positive-depth interval.\n'
    printf 'Model: 100 * (p^DP + (1-p)^DP), p=%s; independent read sampling at a diploid heterozygous locus.\n' "$DP_ALLELE_BALANCE"
    printf 'At DP=0, dropout is 100%% (no reads); zero is excluded from the theoretical elbow.\n'
    printf 'Dropout probabilities are theoretical, not observed genotype error rates.\n'
    printf 'Input BCF\tMethod\tCalculated\tTheoreticalDropout%%\n'
    for i in "${!inputs[@]}"; do
        elbow=$(positive_elbow "$WORK_DIR/input.$i.elbow")
        dropout=NA
        [[ "$elbow" == NA ]] || dropout=$(dropout_pct "$elbow")
        printf '%s\tEmpirical masking elbow\t%s\t%s\n' "${inputs[i]##*/}" "$elbow" "$dropout"
        printf '%s\tTheoretical dropout elbow\t%s\t%s\n' "${inputs[i]##*/}" "$theoretical" "$theoretical_pct"
    done
    printf '\nCANDIDATE RESULTS (tab-delimited):\n'
    printf 'BCF\tminDP\tNewMasked\tMasked%%\tMeanGTMiss%%\tTheoreticalDropout%%\n'
    awk -F '\t' 'BEGIN{OFS="\t"}NR>1{print $3,$2,$10,$11,$12,$13}' "$WORK_DIR/candidates.tsv"
} > "$WORK_DIR/summary.txt"

mv -f -- "$WORK_DIR/baseline.tsv" "$BASELINE_FILE"
mv -f -- "$WORK_DIR/candidates.tsv" "$CANDIDATE_FILE"
mv -f -- "$WORK_DIR/depth_distribution.tsv" "$DEPTH_FILE"
mv -f -- "$WORK_DIR/summary.txt" "$SUMMARY_FILE"
printf 'DP summary written: %s\nBaseline statistics: %s\nCandidate statistics: %s\n' "$SUMMARY_FILE" "$BASELINE_FILE" "$CANDIDATE_FILE"
printf 'Exact depth frequencies: %s\n' "$DEPTH_FILE"
