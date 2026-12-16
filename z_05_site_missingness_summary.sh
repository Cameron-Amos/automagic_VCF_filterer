#!/usr/bin/env bash
# Stage 05: site missingness, SNP/genotype retention, completeness and
# post-filter individual missingness. Interface: SPECIES JOBS_TSV TMP_DIR SUMMARY_DIR
set -euo pipefail
export LC_ALL=C
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/z_05_site_missingness.sh"
(( $# == 4 )) || { printf 'Usage: bash %s SPECIES JOBS_TSV TMP_DIR SUMMARY_DIR\n' "$(basename "$0")" >&2; exit 2; }
SPECIES="$1"; JOBS_TSV="$2"; TMP_DIR="$3"; SUMMARY_DIR="$4"
fail() { pipeline_error "$*"; exit 1; }
mkdir -p "$TMP_DIR" "$SUMMARY_DIR" "$STATS_DIR"
WORK_DIR=$(mktemp -d "$TMP_DIR/smiss_summary.XXXXXXXX")
trap 'rm -rf -- "$WORK_DIR"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
STAGE_CACHE_DIR=${STAGE_CACHE_DIR:-$WORK_DIR/cache}
smiss_init
PREFIX=y_05_s_miss
percentage() { awk -v n="$1" -v d="$2" 'BEGIN{if(d>0)printf "%.6f",100*n/d;else print "NA"}'; }

# Read parent jobs; preserve input and candidate order. BCF basenames are
# unique column identifiers in the wide individual-missingness matrix.
declare -A input_id=() seen_output=() seen_basename=()
inputs=(); job_input=(); job_t=(); job_output=(); caches=(); matrix_tables=(); matrix_names=()
{
    IFS= read -r header || fail 'Empty job table.'
    [[ "$header" == $'input_bcf\tthreshold\toutput_bcf' ]] || fail 'Invalid job-table header.'
    while IFS= read -r row || [[ -n "$row" ]]; do
        [[ "$row" == *$'\t'*$'\t'* ]] || fail 'Malformed job row.'
        input=${row%%$'\t'*}; rest=${row#*$'\t'}; t=${rest%%$'\t'*}; output=${rest#*$'\t'}
        [[ -s "$input" && -n "$output" && "$output" != *$'\t'* ]] || fail "Malformed job: $row"
        validate_threshold s_miss "$t" || fail "Invalid threshold: $t"
        if [[ ! -v 'input_id[$input]' ]]; then
            base=${input##*/}
            [[ ! -v 'seen_basename[$base]' ]] || fail "Duplicate branch basename: $base"
            seen_basename[$base]=1; input_id[$input]=${#inputs[@]}; inputs+=("$input")
        fi
        base=${output##*/}
        [[ ! -v 'seen_output[$output]' && ! -v 'seen_basename[$base]' ]] || fail "Duplicate output: $output"
        seen_output[$output]=1; seen_basename[$base]=1
        job_input+=("${input_id[$input]}"); job_t+=("$t"); job_output+=("$output")
    done
} < "$JOBS_TSV"
(( ${#job_output[@]} > 0 )) || fail 'No Stage 05 jobs.'

# Normalize native sample counts into input-header order and cross-check the
# site-derived totals. If native PSC cannot account for the GTs, use the
# shared exact-GT parser (only a fallback). Never silently accept a mismatch.
normalize_samples() {
    local counts="$1" names="$2" sites="$3" expected_called="$4" expected_missing="$5" method="$6"
    awk -F '\t' -v n="$sites" -v ec="$expected_called" -v em="$expected_missing" -v method="$method" '
        BEGIN{OFS="\t";print "INDV","N_SNP","N_CALLED","N_MISSING","F_MISS","COUNT_METHOD"}
        FILENAME==ARGV[1]{if(FNR>1){if($1 in c || $2!=n || $3!~/^[0-9]+$/ || $4!~/^[0-9]+$/ || $3+$4!=n)bad=1;c[$1]=$3;m[$1]=$4;k++;sc+=$3;sm+=$4}next}
        {if(!($1 in c)||seen[$1]++){bad=1;next}j++;printf "%s\t%.0f\t%.0f\t%.0f\t%.12g\t%s\n",$1,n,c[$1],m[$1],m[$1]/n,method}
        END{if(bad||j!=k||!j||sc!=ec||sm!=em)exit 2}' "$counts" "$names"
}

sample_counts() (
    set -euo pipefail
    local input="$1" names="$2" sites="$3" called="$4" missing="$5" dest="$6" work
    work=$(mktemp -d "$WORK_DIR/psc.XXXXXXXX")
    trap 'rm -rf -- "$work"' EXIT
    printf 'Extracting Stage 05 individual counts: %s\n' "${input##*/}" >&2
    if extract_native_stats "$input" "$work/native" &&
       native_sample_counts "$work/native" "$sites" > "$work/counts" &&
       normalize_samples "$work/counts" "$names" "$sites" "$called" "$missing" native_PSC > "$work/table"; then
        :
    else
        printf 'Using exact GT counts: %s\n' "${input##*/}" >&2
        extract_genotype_stats "$input" "$work/exact" GT
        normalize_samples "$work/exact.samples.tsv" "$names" "$sites" "$called" "$missing" exact_GT > "$work/table" || {
            pipeline_error "Individual and site counts disagree: $input"; return 1;
        }
    fi
    mv -- "$work/table" "$dest"
)

# Individual summary: min, median, mean, max (%), fully missing count,
# extraction method. The input-order count table contains exact denominators.
individual_stats() {
    local table="$1" dist="$2" lo med hi mean fully method
    awk -F '\t' 'NR>1{printf "%.16g\n",100*$4/$2}' "$table" | value_distribution /dev/stdin > "$dist"
    lo=$(weighted_quantiles "$dist" 0 | cut -f2)
    med=$(weighted_median "$dist")
    hi=$(weighted_quantiles "$dist" 100 | cut -f2)
    mean=$(weighted_mean "$dist")
    fully=$(awk -F '\t' 'NR>1&&$4==$2{k++}END{print k+0}' "$table")
    method=$(awk -F '\t' 'NR==2{print $6}' "$table")
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$lo" "$med" "$mean" "$hi" "$fully" "$method"
}

# Site distribution on percentages, weighted by record count. Population SD
# describes the complete incoming set; MAD is the unscaled median deviation.
site_stats() {
    local dist="$1" q lo q1 med q3 hi mad unused sd mean mad_result
    q=$(weighted_quantiles "$dist" 0 25 50 75 100 | cut -f2 | paste -sd '\t' -)
    IFS=$'\t' read -r lo q1 med q3 hi <<< "$q"
    mean=$(weighted_mean "$dist")
    mad_result=$(robust_upper_cutoff "$dist" raw "$MAD_Z")
    IFS=$'\t' read -r unused mad unused <<< "$mad_result"
    sd=$(awk -v m="$mean" '{n+=$2;s+=$2*($1-m)^2}END{printf "%.12g\n",sqrt(s/n)}' "$dist")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$lo" "$q1" "$med" "$mean" "$q3" "$hi" "$sd" "$mad"
}

printf 'input_bcf\trecords\tindividuals\tgenotype_cells\tcalled_genotypes\tmissing_genotypes\tmean_gt_missing_pct\tmin_site_missing_pct\tq1_site_missing_pct\tmedian_site_missing_pct\tmean_site_missing_pct\tq3_site_missing_pct\tmax_site_missing_pct\tsd_site_missing_pct\tmad_site_missing_pct\tfully_represented_sites\tfully_missing_sites\tmin_ind_missing_pct\tmedian_ind_missing_pct\tmean_ind_missing_pct\tmax_ind_missing_pct\tfully_missing_individuals\tcount_method\n' > "$WORK_DIR/baseline.tsv"
printf 'input_bcf\tthreshold\toutput_bcf\tstatus\tindividuals\tmax_missing_individuals\tsnp_removed\tsnp_retained\tsnp_removed_pct\tcalled_lost\tcalled_lost_pct\tmissing_removed\toutput_called\toutput_missing\toutput_cells\tmean_gt_missing_pct\tmin_ind_missing_pct\tmedian_ind_missing_pct\tmean_ind_missing_pct\tmax_ind_missing_pct\tnewly_100pct_missing_individuals\tindividuals_missingness_increased\tindividuals_missingness_decreased\tindividuals_missingness_unchanged\tcount_method\n' > "$WORK_DIR/candidates.tsv"
printf 'input_bcf\toutput_bcf\tthreshold\tindividuals\tinput_snps\toutput_snps\tinput_called\toutput_called\tsnp_retained_pct\tcalled_retained_pct\tcompleteness_pct\n' > "$WORK_DIR/retention.tsv"

# Preparation: reuse the native per-site cache created by the parent.
# Baseline individual counts require one native PSC scan per incoming branch.
expanded=$(expand_range "${CANDIDATE_RANGE[s_miss]}") || fail 'Invalid site-missingness candidate range.'
mapfile -t grid <<< "$expanded"
for t in "${grid[@]}"; do validate_threshold s_miss "$t" || fail "Invalid advisory threshold: $t"; done
hist_files=()
for i in "${!inputs[@]}"; do
    input=${inputs[i]}; p="$WORK_DIR/input.$i"; cache=$(smiss_prepare "$input"); caches+=("$cache")
    IFS=$'\t' read -r sites ind cells called missing < "$cache/meta.tsv"
    sample_counts "$input" "$cache/names" "$sites" "$called" "$missing" "$p.samples.tsv"
    matrix_tables+=("$p.samples.tsv"); matrix_names+=("${input##*/}")
    awk -v n="$ind" 'BEGIN{OFS="\t"}{printf "%.16g\t%.0f\n",100*$1/n,$2}' "$cache/counts.tsv" > "$p.dist"
    bin_distribution "$p.dist" 0 100 "$MISSINGNESS_BIN_WIDTH" > "$p.hist"
    hist_files+=("$p.hist")
    sstats=$(site_stats "$p.dist")
    istats=$(individual_stats "$p.samples.tsv" "$p.ind.dist")
    IFS=$'\t' read -r fully_called fully_missing < <(awk -v n="$ind" '$1==0{c=$2}$1==n{m=$2}END{printf "%.0f\t%.0f\n",c,m}' "$cache/counts.tsv")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${input##*/}" "$sites" "$ind" "$cells" "$called" "$missing" "$(percentage "$missing" "$cells")" "$sstats" "$fully_called" "$fully_missing" "$istats" >> "$WORK_DIR/baseline.tsv"

    # Per-site export retains original genomic order and exact integer counts.
    # Columns correspond only to jobs in this invocation, not stale candidates.
    : > "$p.thresholds"
    for j in "${!job_output[@]}"; do
        if [[ ${job_input[j]} == "$i" ]]; then
            printf '%s\t%s\n' "${job_t[j]}" "$(smiss_cutoff "$ind" "${job_t[j]}")" >> "$p.thresholds"
        fi
    done
    awk -F '\t' '
        FILENAME==ARGV[1]{t[++nt]=$1;cutoff[nt]=$2;next}
        FNR==1{printf "%s\tPCT_MISS",$0;for(j=1;j<=nt;j++)printf "\ts_miss%s",t[j];print "";next}
        {printf "%s\t%.6f",$0,100*$7/$5;for(j=1;j<=nt;j++)printf "\t%d",($7<=cutoff[j]);print ""}' "$p.thresholds" "$cache/sites.tsv" > "$p.site.tsv"
    : > "$p.removed"; : > "$p.lost"; : > "$p.missing"; : > "$p.elbow.curve"
    # Use the configured grid even in selected mode, like earlier summaries.
    for t in "${grid[@]}"; do
        counts=$(smiss_retained "$cache" "$t")
        IFS=$'\t' read -r retained kept_called kept_missing <<< "$counts"
        # Normalization makes integer SNP loss equivalent to percentages,
        # without rounding a linear curve into artificial curvature.
        printf '%s\t%s\n' "$t" "$((sites-retained))" >> "$p.elbow.curve"
    done
    calculate_elbow "$p.elbow.curve" convex > "$p.elbow"
done
hist_axis=$(calculate_axis_max "${hist_files[@]}")

# Predict candidate totals from cached site counts. Recompute native PSC only
# for nonempty output BCFs, where per-individual missingness can change.
for j in "${!job_output[@]}"; do
    i=${job_input[j]}; t=${job_t[j]}; output=${job_output[j]}; input=${inputs[i]}; p="$WORK_DIR/input.$i"; cache=${caches[i]}
    IFS=$'\t' read -r sites ind cells called missing < "$cache/meta.tsv"
    cutoff=$(smiss_cutoff "$ind" "$t")
    counts=$(smiss_retained "$cache" "$t")
    IFS=$'\t' read -r retained kept_called kept_missing <<< "$counts"
    kept_cells=$((retained*ind)); removed=$((sites-retained)); lost=$((called-kept_called)); removed_missing=$((missing-kept_missing))
    (( kept_called+kept_missing==kept_cells && lost>=0 && removed_missing>=0 )) || fail "Inconsistent candidate counts: $output"
    status=complete; samples="$WORK_DIR/job.$j.samples.tsv"
    if (( retained==0 )); then
        status=zero_sites
        [[ ! -e "$output" && ! -e "$output.csi" && ! -e "$output.tbi" ]] || fail "Unexpected output for zero-site candidate: $output"
        # Header-only table yields an all-NA column, not zero or 100% missingness.
        head -n1 "$p.samples.tsv" > "$samples"
        istats=$'NA\tNA\tNA\tNA\tNA\tNA'; increased=NA; decreased=NA; unchanged=NA; newly=NA
    else
        validate_bcf "$output" || fail "Invalid candidate: $output"
        [[ $(count_sites "$output") == "$retained" ]] || fail "Candidate SNP count differs from prediction: $output"
        bcftools query -l "$output" > "$WORK_DIR/job.$j.names"
        cmp -s "$cache/names" "$WORK_DIR/job.$j.names" || fail "Site filtering changed sample identities/order: $output"
        sample_counts "$output" "$cache/names" "$retained" "$kept_called" "$kept_missing" "$samples"
        istats=$(individual_stats "$samples" "$WORK_DIR/job.$j.dist")
        # Compare exact fractions, and export the same counts as a per-candidate report.
        awk -F '\t' -v counts="$WORK_DIR/job.$j.changes" '
            BEGIN{OFS="\t";print "INDV","Before%","After%","Delta%"}
            FILENAME==ARGV[1]{if(FNR>1){n[$1]=$2;m[$1]=$4}next}
            FNR>1{
                d=$4*n[$1]-m[$1]*$2;
                if(d>0)inc++;else if(d<0)dec++;else same++;
                if($4==$2 && m[$1]<n[$1])newly++;
                printf "%s\t%.12g\t%.12g\t%.12g\n",$1,100*m[$1]/n[$1],100*$4/$2,100*d/(n[$1]*$2)
            }
            END{printf "%d\t%d\t%d\t%d\n",inc,dec,same,newly > counts}' \
            "$p.samples.tsv" "$samples" > "$WORK_DIR/job.$j.individual.tsv"
        IFS=$'\t' read -r increased decreased unchanged newly < "$WORK_DIR/job.$j.changes"
        (( increased+decreased+unchanged==ind )) || fail "Individual change counts disagree: $output"
    fi
    matrix_tables+=("$samples"); matrix_names+=("${output##*/}")
    removed_pct=$(percentage "$removed" "$sites"); lost_pct=$(percentage "$lost" "$called"); missing_pct=$(percentage "$kept_missing" "$kept_cells")
    IFS=$'\t' read -r ilow imedian imean ihigh ifully method <<< "$istats"
    (IFS=$'\t'; row=("${input##*/}" "$t" "${output##*/}" "$status" "$ind" "$cutoff" "$removed" "$retained" "$removed_pct" "$lost" "$lost_pct" "$removed_missing" "$kept_called" "$kept_missing" "$kept_cells" "$missing_pct" "$ilow" "$imedian" "$imean" "$ihigh" "$newly" "$increased" "$decreased" "$unchanged" "$method"); printf '%s\n' "${row[*]}") >> "$WORK_DIR/candidates.tsv"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${input##*/}" "${output##*/}" "$t" "$ind" "$sites" "$retained" "$called" "$kept_called" "$(percentage "$retained" "$sites")" "$(percentage "$kept_called" "$called")" "$(percentage "$kept_called" "$kept_cells")" >> "$WORK_DIR/retention.tsv"
    printf '%s\t%s\n' "$t" "$removed_pct" >> "$p.removed"
    printf '%s\t%s\n' "$t" "$lost_pct" >> "$p.lost"
    printf '%s\t%s\n' "$t" "$missing_pct" >> "$p.missing"
done
for i in "${!inputs[@]}"; do
    for tag in removed lost missing; do sort -t $'\t' -k1,1gr -o "$WORK_DIR/input.$i.$tag" "$WORK_DIR/input.$i.$tag"; done
done

# Marginal changes between adjacent investigated thresholds, ascending within each branch.
printf 'input_bcf\tfrom_threshold\tto_threshold\tadditional_snps\tadditional_snp_pct\tadditional_called_gt\tadditional_called_pct\tdelta_completeness_pp\n' > "$WORK_DIR/marginal.tsv"
for i in "${!inputs[@]}"; do
    base=${inputs[i]##*/}; p="$WORK_DIR/input.$i"
    awk -F '\t' -v b="$base" 'NR>1&&$1==b' "$WORK_DIR/retention.tsv" | sort -t $'\t' -k3,3g |
        awk -F '\t' 'BEGIN{OFS="\t"} NR>1{
            ds=$6-ps; dc=$8-pc;
            printf "%s\t%s\t%s\t%d\t%.12g\t%d\t%s\t%s\n",$1,pt,$3,ds,100*ds/$5,dc,($7? sprintf("%.12g",100*dc/$7):"NA"),($6&&ps? sprintf("%.12g",100*$8/($6*$4)-100*pc/(ps*$4)):"NA")
        }{pt=$3;ps=$6;pc=$8}' > "$p.marginal"
    cat "$p.marginal" >> "$WORK_DIR/marginal.tsv"
done

# Wide missingness matrix: original VCF sample order followed by any unseen
# branch IDs. NA = absent from the branch or undefined (zero SNPs).
: > "$WORK_DIR/original.names"
if [[ -s "$INPUT_VCF" ]]; then bcftools query -l "$INPUT_VCF" > "$WORK_DIR/original.names"; fi
printf '%s\n' "${matrix_names[@]}" > "$WORK_DIR/branch.names"
awk -F '\t' '
    function add(s){if(!(s in seen)){seen[s]=1;name[++n]=s}}
    FILENAME==ARGV[1]{branch[++b]=$0;next}
    FILENAME==ARGV[2]{add($0);next}
    FNR==1{col++;next}
    {add($1);v[$1,col]=sprintf("%.6f",100*$4/$2)}
    END{printf "INDV";for(j=1;j<=b;j++)printf "\t%s",branch[j];print "";
        for(i=1;i<=n;i++){printf "%s",name[i];for(j=1;j<=b;j++)printf "\t%s",((name[i] SUBSEP j) in v?v[name[i],j]:"NA");print ""}}' "$WORK_DIR/branch.names" "$WORK_DIR/original.names" "${matrix_tables[@]}" > "$WORK_DIR/matrix.tsv"

{
    printf '%s — STAGE 05: SITE MISSINGNESS FILTER\n' "$SPECIES"
    printf '%s\n' '======================================================================='
    printf 'Input branches: %s\nCandidate jobs: %s\n' "${#inputs[@]}" "${#job_output[@]}"
    printf 'Retain SNPs with missingness <= threshold (%%); any missing allele counts as missing GT.\n'
    printf 'Cutoff = floor(threshold * incoming sample count / 100). Equality is retained.\n'
    printf 'Sample identities and retained GT are unchanged; no MAF or other filter is applied.\n'
    printf 'Zero-site candidates have no BCF; undefined percentages are NA.\n'
    printf 'Candidate plots share a fixed 0–100%% scale. Individual missingness is recalculated, not filtered.\n'
    plot_section_header 'INCOMING BRANCH TOTALS (summed; samples can occur in multiple branches)'
    awk -F '\t' 'NR>1{s+=$2;i+=$3;t+=$4;c+=$5;m+=$6}END{printf "  SNP records: %.0f\n  Individuals: %.0f\n  Genotype cells: %.0f\n  Called GT: %.0f\n  Missing GT: %.0f (%.3f%%)\n",s,i,t,c,m,100*m/t}' "$WORK_DIR/baseline.tsv"
    for i in "${!inputs[@]}"; do
        input=${inputs[i]}; p="$WORK_DIR/input.$i"; base=${input##*/}; stem=${base%.*}
        plot_section_header "INPUT BCF: $base"
        awk -F '\t' -v r="$((i+2))" 'NR==r{
            printf "  SNPs: %s | Individuals: %s | Called GT: %s | Missing GT: %s (%.3f%%)\n",$2,$3,$5,$6,$7;
            printf "  Site missingness (%%): min %.3f | Q1 %.3f | median %.3f | mean %.3f | Q3 %.3f | max %.3f\n",$8,$9,$10,$11,$12,$13;
            printf "  Site missingness SD (population): %.3f | MAD (unscaled): %.3f\n  Fully represented SNPs: %s | Completely missing SNPs: %s\n",$14,$15,$16,$17;
            printf "  Individual missingness (%%): min %.3f | median %.3f | mean %.3f | max %.3f\n  Already 100%% missing individuals (input): %s | Count method: %s\n",$18,$19,$20,$21,$22,$23}' "$WORK_DIR/baseline.tsv"
        printf '\nSITE MISSINGNESS DISTRIBUTION (SNP counts; bin width %s percentage points)\n' "$MISSINGNESS_BIN_WIDTH"
        plot_histogram "$p.hist" "$hist_axis" "$PLOT_WIDTH"
        printf '\nSNPS RETAINED (%% of incoming SNPs)\n'; awk -F '\t' 'BEGIN{OFS="\t"}{print $1,100-$2}' "$p.removed" > "$p.retained"; plot_candidate_bars "$p.retained" 100 "$PLOT_WIDTH"
        printf '\nCALLED GENOTYPES RETAINED (%% of incoming called GT)\n'; awk -F '\t' 'BEGIN{OFS="\t"}{print $1,($2=="NA"?"NA":100-$2)}' "$p.lost" > "$p.kept"; plot_candidate_bars "$p.kept" 100 "$PLOT_WIDTH"
        printf '\nMATRIX COMPLETENESS (%% of retained cells)\n'; awk -F '\t' 'BEGIN{OFS="\t"}{print $1,($2=="NA"?"NA":100-$2)}' "$p.missing" > "$p.complete"; plot_candidate_bars "$p.complete" 100 "$PLOT_WIDTH"
        printf '\nMARGINAL RETENTION BETWEEN CANDIDATE THRESHOLDS\n'
        if [[ -s "$p.marginal" ]]; then
            { printf 'Interval\tAdditionalSNPs\tAdditionalSNP%%\tAdditionalGT\tAdditionalGT%%\tDeltaCompleteness(pp)\n'
              awk -F '\t' 'function f(x){return x=="NA"?x:sprintf("%.3f",x)} BEGIN{OFS="\t"}{print $2 " -> " $3,$4,f($5),$6,f($7),f($8)}' "$p.marginal"
            } | print_table
        else
            printf 'Not applicable: only one threshold.\n'
        fi
        printf '\nINDIVIDUAL MISSINGNESS AFTER SITE FILTERING (%%; changes relative to input BCF)\n'
        { printf 'maxSiteMiss\tMinIndMiss%%\tMedianIndMiss%%\tMeanIndMiss%%\tMaxIndMiss%%\tIncreased\tDecreased\tUnchanged\tNewly100%%Missing\n'
          awk -F '\t' -v b="$base" 'function f(x){return x=="NA"?x:sprintf("%.3f",x)} BEGIN{OFS="\t"}NR>1&&$1==b{print $2,f($17),f($18),f($19),f($20),$22,$23,$24,$21}' "$WORK_DIR/candidates.tsv"
        } | print_table
        printf '\nSite statistics: %s/%s.site_missingness.tsv\n' "$STATS_DIR" "$stem"
    done
    if (( ${#inputs[@]}>1 )); then
        for spec in '9:SNPS REMOVED' '11:CALLED GT LOST' '16:OVERALL GT MISSINGNESS'; do
            col=${spec%%:*}; title=${spec#*:}
            plot_section_header "CROSS-BRANCH COMPARISON — $title (%)"
            awk -F '\t' -v OFS='\t' -v c="$col" 'NR>1{print $2,$2 "% / " $1,$c}' "$WORK_DIR/candidates.tsv" | sort -t $'\t' -k1,1gr -k2,2 | cut -f2- > "$WORK_DIR/compare.plot"
            plot_branch_comparison "$WORK_DIR/compare.plot" 100 "$PLOT_WIDTH"
        done
    fi
    printf '\nBaseline TSV: %s.baseline_statistics.tsv\nCandidate TSV: %s.candidate_statistics.tsv\nRetention/completeness TSV: %s.retention_completeness.tsv\nIndividual matrix: %s.individual_missingness_matrix.tsv (%%; NA = absent or zero SNPs)\n' "$PREFIX" "$PREFIX" "$PREFIX" "$PREFIX"
    printf 'Marginal retention TSV: %s.marginal_retention.tsv\nPer-candidate individual comparisons: %s/<candidate BCF stem>.individual_missingness.tsv\n' "$PREFIX" "$STATS_DIR"
    plot_section_header 'MATHEMATICAL RECOMMENDATIONS (advisory only)'
    printf 'Empirical SNP-loss elbow: normalized endpoint-chord distance below the chord (convex decreasing curve).\n'
    printf 'Configured site missingness grid (%%): %s\n' "${grid[*]}"
    printf 'NA if fewer than three points, flat endpoints, or no positive distance > 1e-12. Range-dependent; not an automatic selection.\n'
    { printf 'Input BCF\tMethod\tCalculated\tChordDistance\n'
    for i in "${!inputs[@]}"; do
        IFS=$'\t' read -r elbow distance < "$WORK_DIR/input.$i.elbow"
        if [[ "$distance" == NA ]] || ! awk -v d="$distance" 'BEGIN{exit !(d>1e-12)}'; then elbow=NA; distance=NA; fi
        printf '%s\tEmpirical SNP-loss elbow\t%s\t%s\n' "${inputs[i]##*/}" "$elbow" "$distance" | awk -F '\t' 'BEGIN{OFS="\t"}{if($3!="NA")$3=sprintf("%.3f",$3);if($4!="NA")$4=sprintf("%.3f",$4);print}'
    done; } | print_table
    printf '\nCANDIDATE RESULTS:\n'
    { printf 'BCF\tmaxSiteMiss\tSNPRemoved\tSNPRetained\tSNPRemoved%%\tCalledLost\tCalledLost%%\tMissingRemoved\tMeanGTMiss%%\tMedianIndMiss%%\tMaxIndMiss%%\tStatus\n'
    awk -F '\t' 'function f(x){return x=="NA"?x:sprintf("%.3f",x)} BEGIN{OFS="\t"}NR>1{print $3,$2,$7,$8,f($9),$10,f($11),$12,f($16),f($18),f($20),$4}' "$WORK_DIR/candidates.tsv"; } | print_table
} > "$WORK_DIR/summary.txt"

for i in "${!inputs[@]}"; do
    base=${inputs[i]##*/}; stem=${base%.*}
    mv -f -- "$WORK_DIR/input.$i.site.tsv" "$STATS_DIR/$stem.site_missingness.tsv"
done
for j in "${!job_output[@]}"; do
    base=${job_output[j]##*/}; stem=${base%.*}
    if [[ -f "$WORK_DIR/job.$j.individual.tsv" ]]; then
        mv -f -- "$WORK_DIR/job.$j.individual.tsv" "$STATS_DIR/$stem.individual_missingness.tsv"
    else
        rm -f -- "$STATS_DIR/$stem.individual_missingness.tsv"
    fi
done
mv -f -- "$WORK_DIR/marginal.tsv" "$SUMMARY_DIR/$PREFIX.marginal_retention.tsv"
mv -f -- "$WORK_DIR/baseline.tsv" "$SUMMARY_DIR/$PREFIX.baseline_statistics.tsv"
mv -f -- "$WORK_DIR/candidates.tsv" "$SUMMARY_DIR/$PREFIX.candidate_statistics.tsv"
mv -f -- "$WORK_DIR/retention.tsv" "$SUMMARY_DIR/$PREFIX.retention_completeness.tsv"
mv -f -- "$WORK_DIR/matrix.tsv" "$SUMMARY_DIR/$PREFIX.individual_missingness_matrix.tsv"
mv -f -- "$WORK_DIR/summary.txt" "$SUMMARY_DIR/$PREFIX.summary.txt"
printf 'Site missingness summary written: %s\nSite statistics: %s\n' "$SUMMARY_DIR/$PREFIX.summary.txt" "$STATS_DIR"
