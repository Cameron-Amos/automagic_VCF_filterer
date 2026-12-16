#!/usr/bin/env bash
# Stage 04: individual missingness distributions, sample retention and advice.
# Interface: SPECIES JOBS_TSV TMP_DIR SUMMARY_DIR
set -euo pipefail
export LC_ALL=C
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
# Reuse the filter's exact counting and threshold-selection functions.
source "$SCRIPT_DIR/z_04_individual_missingness.sh"
(( $# == 4 )) || { printf 'Usage: bash %s SPECIES JOBS_TSV TMP_DIR SUMMARY_DIR\n' "$(basename "$0")" >&2; exit 2; }
SPECIES="$1"; JOBS_TSV="$2"; TMP_DIR="$3"; SUMMARY_DIR="$4"
fail() { pipeline_error "$*"; exit 1; }
mkdir -p "$TMP_DIR" "$SUMMARY_DIR" "$STATS_DIR"
WORK_DIR=$(mktemp -d "$TMP_DIR/imiss_summary.XXXXXXXX")
trap 'rm -rf -- "$WORK_DIR"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
STAGE_CACHE_DIR=${STAGE_CACHE_DIR:-$WORK_DIR/cache}
imiss_init
PREFIX=y_04_i_miss
# Keep numerical precision in machine-readable TSVs and calculations.
# Round displayed statistics to three decimal places, not filter thresholds.
percentage() { awk -v n="$1" -v d="$2" 'BEGIN{if(d>0)printf "%.16g",100*n/d;else print "NA"}'; }

# Use the shared table formatter when installed. A local fallback allows
# upgrading this summary without touching the shared filter library (and
# therefore without invalidating already generated BCFs in the parent).
if ! declare -F print_table >/dev/null; then
    print_table() {
        if command -v column >/dev/null 2>&1; then
            column -t -s $'\t' "$@"
        else
            # Portable fallback for systems without util-linux column.
            awk -F '\t' '
                {n++; fields[n]=NF;
                 for(i=1;i<=NF;i++){cell[n,i]=$i;if(length($i)>width[i])width[i]=length($i)}}
                END{for(r=1;r<=n;r++){for(i=1;i<=fields[r];i++)
                     if(i<fields[r])printf "%-*s  ",width[i],cell[r,i];else printf "%s",cell[r,i];print ""}}' "$@"
        fi
    }
fi

# Read all jobs; preserve parent branch order and each unique input basename.
declare -A input_id=() seen_output=() seen_basename=()
inputs=(); job_input=(); job_t=(); job_output=(); tables=()
{
    IFS= read -r header || fail 'Empty job table.'
    [[ "$header" == $'input_bcf\tthreshold\toutput_bcf' ]] || fail 'Invalid job-table header.'
    while IFS= read -r row || [[ -n "$row" ]]; do
        [[ "$row" == *$'\t'*$'\t'* ]] || fail 'Malformed job row.'
        input=${row%%$'\t'*}; rest=${row#*$'\t'}; t=${rest%%$'\t'*}; output=${rest#*$'\t'}
        [[ -s "$input" && -n "$output" && "$output" != *$'\t'* ]] || fail "Malformed job: $row"
        validate_threshold i_miss "$t" || fail "Invalid threshold: $t"
        [[ ! -v 'seen_output[$output]' ]] || fail "Duplicate output: $output"
        seen_output[$output]=1
        if [[ ! -v 'input_id[$input]' ]]; then
            base=${input##*/}
            [[ ! -v 'seen_basename[$base]' ]] || fail "Duplicate input basename: $base"
            seen_basename[$base]=1; input_id[$input]=${#inputs[@]}; inputs+=("$input")
        fi
        job_input+=("${input_id[$input]}"); job_t+=("$t"); job_output+=("$output")
    done
} < "$JOBS_TSV"
(( ${#job_output[@]} > 0 )) || fail 'No Stage 04 jobs.'

printf 'input_bcf\trecords\tindividuals\tgenotype_cells\tcalled_genotypes\tmissing_genotypes\tmean_gt_missing_pct\tmin_ind_missing_pct\tmedian_ind_missing_pct\tmean_ind_missing_pct\tmax_ind_missing_pct\tfully_missing_individuals\tcount_method\n' > "$WORK_DIR/baseline.tsv"
printf 'input_bcf\tthreshold\toutput_bcf\tstatus\trecords\tind_removed\tind_retained\tind_removed_pct\tcalled_lost\tcalled_lost_pct\tmissing_removed\toutput_called\toutput_missing\toutput_cells\tmean_gt_missing_pct\n' > "$WORK_DIR/candidates.tsv"

# A compact rank plot: every observation is mapped to a character cell.
# Multiple points may occupy the same cell; no smoothing or interpolation.
rank_curve() {
    awk -F '\t' -v w=72 -v h=20 '
        NR>1{x[++n]=100*$5/$3}
        END{if(!n){print "(no observations)";exit}if(n<w)w=n;
            for(i=1;i<=n;i++){c=(n==1?0:int((i-1)*(w-1)/(n-1)+0.5));r=int((100-x[i])*h/100+0.5);a[r,c]=1}
            for(r=0;r<=h;r++){printf "%3d%% |",100-r*100/h;for(c=0;c<w;c++)printf "%s",((r SUBSEP c) in a?"*":" ");print ""}
            printf "     +";for(c=0;c<w;c++)printf "-";print "";
            printf "      Rank 1 (most missing) to %d (least missing)\n",n}' "$1"
}

hist_files=()
for i in "${!inputs[@]}"; do
    input=${inputs[i]}; p="$WORK_DIR/input.$i"; table=$(imiss_prepare "$input"); tables+=("$table")
    aggregate_sample_counts "$table" > "$p.counts"
    IFS=$'\t' read -r sites ind cells called missing fraction < "$p.counts"
    # Rank using integer missing counts (identical site denominator per input).
    { head -n1 "$table"; tail -n +2 "$table" | sort -t $'\t' -k4,4nr -k1,1; } > "$p.sorted"
    awk -F '\t' 'NR>1{printf "%.16g\n",100*$4/$2}' "$p.sorted" > "$p.raw"
    value_distribution "$p.raw" > "$p.dist"
    bin_distribution "$p.dist" 0 100 "$MISSINGNESS_BIN_WIDTH" > "$p.hist"
    hist_files+=("$p.hist")
    robust_upper_cutoff "$p.dist" raw "$MAD_Z" > "$p.mad"
    detect_missingness_gap "$p.raw" > "$p.gap"
    read -r low high < <(awk 'NR==1{lo=$1}{hi=$1}END{print lo,hi}' "$p.dist")
    median=$(weighted_median "$p.dist"); mean=$(weighted_mean "$p.dist")
    fully=$(awk -F '\t' 'NR>1&&$4==$2{n++}END{print n+0}' "$table")
    method=$(awk -F '\t' 'NR==2{print $6}' "$table")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${input##*/}" "$sites" "$ind" "$cells" "$called" "$missing" "$(percentage "$missing" "$cells")" "$low" "$median" "$mean" "$high" "$fully" "$method" >> "$WORK_DIR/baseline.tsv"
    # All tested thresholds for this input, in parent order.
    : > "$p.thresholds"
    for j in "${!job_output[@]}"; do
        if [[ ${job_input[j]} == "$i" ]]; then printf '%s\n' "${job_t[j]}" >> "$p.thresholds"; fi
    done
    awk -F '\t' '
        FILENAME==ARGV[1]{t[++nt]=$0;next}
        FNR==1{printf "Rank\tINDV\tN_SNP\tN_CALLED\tN_MISSING\tF_MISS\tPCT_MISS";for(j=1;j<=nt;j++)printf "\ti_miss%s",t[j];print "";next}
        {printf "%d\t%s\t%s\t%s\t%s\t%.12g\t%.12g",++r,$1,$2,$3,$4,$4/$2,100*$4/$2;
         for(j=1;j<=nt;j++)printf "\t%d",(100*$4<=t[j]*$2+1e-12*(t[j]*$2+1));print ""}' "$p.thresholds" "$p.sorted" > "$p.individual.tsv"
    awk -F '\t' 'NR>1{printf "%d %s\t%.12g\n",$1,$2,100*$5/$3}' "$p.individual.tsv" > "$p.bars"
    { printf 'INDIVIDUAL MISSINGNESS: %s\nRanked from most to least missing; %% of input SNPs.\n\n' "${input##*/}"; plot_bars "$p.bars" 100 "$PLOT_WIDTH" 3 '%'; } > "$p.individual.txt"
    : > "$p.removed"; : > "$p.lost"; : > "$p.missing"
done
hist_axis=$(calculate_axis_max "${hist_files[@]}")

# Predict all candidate counts from the shared input table. Only inspect
# output headers/indexes, not every output GT. Subsetting leaves records/GT intact.
for j in "${!job_output[@]}"; do
    i=${job_input[j]}; t=${job_t[j]}; output=${job_output[j]}; input=${inputs[i]}; p="$WORK_DIR/input.$i"; table=${tables[i]}
    IFS=$'\t' read -r sites ind cells called missing fraction < "$p.counts"
    imiss_select "$table" "$t" > "$p.keep.$j"
    read -r retained kept_called kept_missing < <(awk -F '\t' '
        FILENAME==ARGV[1]{keep[$0]=1;next}
        FNR>1&&($1 in keep){n++;c+=$3;m+=$4}
        END{printf "%.0f %.0f %.0f\n",n,c,m}' "$p.keep.$j" "$table")
    status=complete
    if (( retained == 0 )); then
        status=zero_samples
        [[ ! -e "$output" && ! -e "$output.csi" ]] || fail "Unexpected output for zero-retention candidate: $output"
    else
        validate_bcf "$output" || fail "Invalid candidate: $output"
        [[ $(count_sites "$output") == "$sites" ]] || fail "Individual filtering changed record count: $output"
        bcftools query -l "$output" > "$p.actual.$j"
        cmp -s "$p.keep.$j" "$p.actual.$j" || fail "Candidate sample identities/order differ: $output"
    fi
    removed=$((ind-retained)); lost=$((called-kept_called)); removed_missing=$((missing-kept_missing)); kept_cells=$((retained*sites))
    (( kept_called+kept_missing == kept_cells )) || fail "Inconsistent candidate counts: $output"
    removed_pct=$(percentage "$removed" "$ind"); lost_pct=$(percentage "$lost" "$called"); missing_pct=$(percentage "$kept_missing" "$kept_cells")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${input##*/}" "$t" "${output##*/}" "$status" "$sites" "$removed" "$retained" "$removed_pct" "$lost" "$lost_pct" "$removed_missing" "$kept_called" "$kept_missing" "$kept_cells" "$missing_pct" >> "$WORK_DIR/candidates.tsv"
    printf '%s\t%s\n' "$t" "$removed_pct" >> "$p.removed"
    printf '%s\t%s\n' "$t" "$lost_pct" >> "$p.lost"
    printf '%s\t%s\n' "$t" "$missing_pct" >> "$p.missing"
done
for i in "${!inputs[@]}"; do
    for tag in removed lost missing; do sort -t $'\t' -k1,1gr -o "$WORK_DIR/input.$i.$tag" "$WORK_DIR/input.$i.$tag"; done
done

# Wide missingness matrix. Original sample order first, then unseen IDs from
# each branch in order. NA = absent sample; 100 = present but all GT missing.
: > "$WORK_DIR/original.names"
if [[ -s "$INPUT_VCF" ]]; then bcftools query -l "$INPUT_VCF" > "$WORK_DIR/original.names"; fi
for i in "${!inputs[@]}"; do
    printf '%s\n' "${inputs[i]##*/}"
done > "$WORK_DIR/branch.names"
awk -F '\t' '
    function add(s){if(!(s in seen)){seen[s]=1;name[++n]=s}}
    FILENAME==ARGV[1]{branch[++b]=$0;next}
    FILENAME==ARGV[2]{add($0);next}
    FNR==1{col++;next}
    {add($1);v[$1,col]=sprintf("%.12g",100*$4/$2)}
    END{printf "INDV";for(j=1;j<=b;j++)printf "\t%s",branch[j];print "";
        for(i=1;i<=n;i++){printf "%s",name[i];for(j=1;j<=b;j++)printf "\t%s",((name[i] SUBSEP j) in v?v[name[i],j]:"NA");print ""}}' "$WORK_DIR/branch.names" "$WORK_DIR/original.names" "${tables[@]}" > "$WORK_DIR/matrix.tsv"

{
    printf '%s — STAGE 04: INDIVIDUAL MISSINGNESS FILTER\n' "$SPECIES"
    printf '%s\n' '======================================================================='
    printf 'Input branches: %s\nCandidate jobs: %s\n' "${#inputs[@]}" "${#job_output[@]}"
    printf 'Retain individuals with missingness <= threshold (%%); any missing allele counts as missing GT.\n'
    printf 'All input records are retained; output GT counts are derived from retained input samples.\n'
    printf 'Zero-sample candidates have no output BCF; undefined percentages are NA.\n'
    printf 'Candidate plots share a fixed 0–100%% scale.\n'
    plot_section_header 'INCOMING BRANCH TOTALS (summed; samples can occur in multiple branches)'
    awk -F '\t' 'NR>1{s+=$2;i+=$3;t+=$4;c+=$5;m+=$6}END{printf "  SNP records: %.0f\n  Individuals: %.0f\n  Genotype cells: %.0f\n  Called GT: %.0f\n  Missing GT: %.0f (%.3f%%)\n",s,i,t,c,m,100*m/t}' "$WORK_DIR/baseline.tsv"
    for i in "${!inputs[@]}"; do
        input=${inputs[i]}; p="$WORK_DIR/input.$i"; base=${input##*/}; stem=${base%.*}
        plot_section_header "INPUT BCF: $base"
        awk -F '\t' -v r="$((i+2))" 'NR==r{printf "  SNPs: %s | Individuals: %s | Called GT: %s | Missing GT: %s (%.3f%%)\n  Missingness (%%): min %.3f | median %.3f | mean %.3f | max %.3f\n  Fully missing individuals: %s | Count method: %s\n",$2,$3,$5,$6,$7,$8,$9,$10,$11,$12,$13}' "$WORK_DIR/baseline.tsv"
        printf '\nINDIVIDUAL MISSINGNESS DISTRIBUTION (individual counts; bin width %s percentage points)\n' "$MISSINGNESS_BIN_WIDTH"
        plot_histogram "$p.hist" "$hist_axis" "$PLOT_WIDTH"
        printf '\nRANKED INDIVIDUAL MISSINGNESS CURVE (all individuals; compact raster)\n'
        printf '  Y: missingness (%%); X: rank, sorted independently for each input BCF.\n'
        printf '  Steep sections indicate larger rank-to-rank differences; flat sections indicate similar missingness.\n'
        printf '  Each character cell may represent multiple individuals; ranks do not identify the same sample across branches.\n'
        rank_curve "$p.individual.tsv"
        printf '\nINDIVIDUALS REMOVED (%% of input individuals)\n'; plot_candidate_bars "$p.removed" 100 "$PLOT_WIDTH"
        printf '\nCALLED GENOTYPES LOST (%% of input called GT)\n'; plot_candidate_bars "$p.lost" 100 "$PLOT_WIDTH"
        printf '\nOVERALL GENOTYPE MISSINGNESS (%% of retained cells)\n'; plot_candidate_bars "$p.missing" 100 "$PLOT_WIDTH"
        printf '\nIndividual reports: %s/%s.individual_missingness.{txt,tsv}\n' "$STATS_DIR" "$stem"
    done
    if (( ${#inputs[@]} > 1 )); then
        for spec in '8:INDIVIDUALS REMOVED' '10:CALLED GT LOST' '15:OVERALL GT MISSINGNESS'; do
            col=${spec%%:*}; title=${spec#*:}
            plot_section_header "CROSS-BRANCH COMPARISON — $title (%)"
            awk -F '\t' -v OFS='\t' -v c="$col" 'NR>1{print $2,$2 "% / " $1,$c}' "$WORK_DIR/candidates.tsv" | sort -t $'\t' -k1,1gr -k2,2 | cut -f2- > "$WORK_DIR/compare.plot"
            plot_branch_comparison "$WORK_DIR/compare.plot" 100 "$PLOT_WIDTH"
        done
    fi
    printf '\nBaseline TSV: %s.baseline_statistics.tsv\nCandidate TSV: %s.candidate_statistics.tsv\nIndividual matrix: %s.individual_missingness_matrix.tsv (%%; NA = absent)\n' "$PREFIX" "$PREFIX" "$PREFIX"
    plot_section_header 'MATHEMATICAL RECOMMENDATIONS (advisory only)'
    printf 'MAD: median + %s * MAD / 0.67449; NA if MAD=0 or cutoff exceeds 100%%.\n' "$MAD_Z"
    printf 'Gap: largest adjacent gap with >=5%% and >=2 samples on each side; gap >=3 times median positive gap.\n'
    printf 'Recommendations are rounded for display; calculations and filtering use unrounded values.\n\n'
    {
        printf 'Input BCF\tMethod\tCalculated\tDetails\n'
        for i in "${!inputs[@]}"; do
            p="$WORK_DIR/input.$i"; base=${inputs[i]##*/}
            awk -F '\t' -v base="$base" '
                function fmt(x){return x=="NA"?"NA":sprintf("%.3f",x)}
                {cutoff=($3=="NA"||$3+0>100?"NA":fmt($3));
                 printf "%s\tRobust MAD\t%s\tmedian=%s; MAD=%s; raw_cutoff=%s\n",base,cutoff,fmt($1),fmt($2),fmt($3)}' "$p.mad"
            awk -F '\t' -v base="$base" '
                function fmt(x){return x=="NA"?"NA":sprintf("%.3f",x)}
                {printf "%s\tMissingness gap\t%s\tlower=%s; upper=%s; gap=%s; n_below=%s; n_above=%s\n",base,fmt($3),fmt($1),fmt($2),fmt($4),$5,$6}' "$p.gap"
        done
    } > "$WORK_DIR/recommendations.display.tsv"
    print_table "$WORK_DIR/recommendations.display.tsv"
    printf '\nCANDIDATE RESULTS:\n'
    {
        printf 'BCF\tmaxIndMiss\tIndRemoved\tIndRetained\tIndRemoved%%\tCalledLost\tCalledLost%%\tMissingRemoved\tMeanGTMiss%%\tStatus\n'
        awk -F '\t' 'BEGIN{OFS="\t"}function fmt(x){return x=="NA"?"NA":sprintf("%.3f",x)}
            NR>1{print $3,$2,$6,$7,fmt($8),$9,fmt($10),$11,fmt($15),$4}' "$WORK_DIR/candidates.tsv"
    } > "$WORK_DIR/candidates.display.tsv"
    print_table "$WORK_DIR/candidates.display.tsv"
} > "$WORK_DIR/summary.txt"

for i in "${!inputs[@]}"; do
    base=${inputs[i]##*/}; stem=${base%.*}
    mv -f -- "$WORK_DIR/input.$i.individual.tsv" "$STATS_DIR/$stem.individual_missingness.tsv"
    mv -f -- "$WORK_DIR/input.$i.individual.txt" "$STATS_DIR/$stem.individual_missingness.txt"
done
mv -f -- "$WORK_DIR/baseline.tsv" "$SUMMARY_DIR/$PREFIX.baseline_statistics.tsv"
mv -f -- "$WORK_DIR/candidates.tsv" "$SUMMARY_DIR/$PREFIX.candidate_statistics.tsv"
mv -f -- "$WORK_DIR/matrix.tsv" "$SUMMARY_DIR/$PREFIX.individual_missingness_matrix.tsv"
mv -f -- "$WORK_DIR/summary.txt" "$SUMMARY_DIR/$PREFIX.summary.txt"
printf 'Individual missingness summary written: %s\nIndividual reports: %s\n' "$SUMMARY_DIR/$PREFIX.summary.txt" "$STATS_DIR"
