#!/usr/bin/env bash
# ==============================================================================
# ERNA RADseq filtering pipeline — shared functions
# Source after z_00_pipeline_config.sh. No work is performed when sourced.
# Bash 5.1+, BCFtools 1.22, POSIX awk, GNU coreutils.
# Tables passed to mathematical/plotting functions are headerless TSV unless noted.
# ============================================================================== 

# ==============================================================================
# 01. PIPELINE AND BCFTOOLS UTILITIES
# ============================================================================== 


pipeline_error() { printf 'ERROR: %s\n' "$*" >&2; return 1; }

# Numeric range, calculated on an integer grid to avoid decimal drift.
# Output: one candidate per line. Trailing decimal zeros are retained to the
# precision of the supplied range, e.g. 0.01:0.05:0.01.
expand_range() {
    LC_ALL=C awk -v range="$1" 'BEGIN {
        if (split(range,a,":")!=3) exit 1
        p=0
        for(i=1;i<=3;i++) {
            if(a[i]!~/^[0-9]+(\.[0-9]+)?$/) exit 1
            n=split(a[i],b,"."); if(n==2 && length(b[2])>p) p=length(b[2])
        }
        if(p>9) exit 1
        s=10^p; lo=int(a[1]*s+0.5); hi=int(a[2]*s+0.5); step=int(a[3]*s+0.5)
        if(step<=0 || hi<lo || (hi-lo)/step>100000 || hi>=1e15) exit 1
        for(i=lo;i<=hi;i+=step) printf "%.*f\n",p,i/s
    }' || pipeline_error "Invalid candidate range: $1"
}

# Validate stage thresholds without restricting them to the candidate grid.
validate_threshold() {
    local stage="$1" value="$2"
    if [[ "$stage" == bi ]]; then
        [[ -z "$value" ]] || pipeline_error 'bi does not accept a numerical threshold'
        return
    fi
    LC_ALL=C awk -v s="$stage" -v t="$value" 'BEGIN {
        if(t!~/^[0-9]+(\.[0-9]+)?$/) exit 1
        t+=0
        if(s=="gq" || s=="min_dp") exit (t!=int(t))
        if(s=="i_miss" || s=="s_miss") exit (t>100)
        if(s=="maf") exit (t>0.5)
        if(s=="max_m_dp") exit 0
        exit 1
    }' || pipeline_error "Invalid threshold for ${stage}: ${value}"
}

# Canonical filename token: 25.0 -> 25; MAF 0.03 -> 03; 12.5 -> 12p5.
threshold_token() {
    local stage="$1" value="$2" whole frac
    validate_threshold "$stage" "$value" || return 1
    whole="${value%%.*}"
    while [[ ${#whole} -gt 1 && "$whole" == 0* ]]; do whole="${whole#0}"; done
    frac=""
    if [[ "$value" == *.* ]]; then
        frac="${value#*.}"
        while [[ "$frac" == *0 ]]; do frac="${frac%0}"; done
    fi
    if [[ "$stage" == maf ]]; then
        # Keep at least two places, so 0.1 -> 10 and 0.01 -> 01.
        while [[ ${#frac} -lt 2 ]]; do frac+="0"; done
        printf '%s\n' "$frac"
    elif [[ -n "$frac" ]]; then printf '%sp%s\n' "$whole" "$frac"
    else printf '%s\n' "$whole"
    fi
}

# Output basename, not path. Original Stacks input gets the SPECIES prefix.
make_output_name() {
    local input="$1" stage="$2" threshold="${3:-}" stem token
    if [[ "$input" == *.bcf ]]; then
        stem="${input##*/}"; stem="${stem%.bcf}"
    else
        stem="${SPECIES:?SPECIES is not configured}"
    fi
    validate_threshold "$stage" "$threshold" || return 1
    if [[ "$stage" == bi ]]; then printf '%s.bi.bcf\n' "$stem"
    else
        token=$(threshold_token "$stage" "$threshold") || return 1
        printf '%s.%s%s.bcf\n' "$stem" "$stage" "$token"
    fi
}

# Native sample and indexed site counts. For an unindexed input VCF/BCF,
# count_sites streams only positions; never parse the full VCF in awk.
count_individuals() (
    set -o pipefail
    bcftools query -l "$1" | awk 'END{print NR+0}'
)
count_sites() (
    set -o pipefail
    local input="$1" n
    if [[ -s "${input}.csi" && ! "$input" -nt "${input}.csi" ]] &&
       n=$(bcftools index -n "$input" 2>/dev/null) && [[ "$n" =~ ^[0-9]+$ ]]; then
        printf '%s\n' "$n"
    else
        bcftools query -f '%POS\n' "$input" | awk 'END{print NR+0}'
    fi
)

# Validate newly generated BCFs and inputs to statistical reports.
# This is not a reuse decision: the parent trusts the expected filename.
validate_bcf() {
    local file="$1" n samples
    [[ -s "$file" && -s "${file}.csi" && ! "$file" -nt "${file}.csi" ]] || return 1
    n=$(bcftools index -n "$file") || return 1
    [[ "$n" =~ ^[0-9]+$ && "$n" -gt 0 ]] || return 1
    samples=$(count_individuals "$file") || return 1
    [[ "$samples" -gt 0 ]]
}

# Execute a command (or shell function) that writes compressed BCF to stdout.
# Publish the final filename only after filtering, indexing and validation.
# Failed temporary outputs are retained as .bcf.ERROR (latest failure).
# An uncatchable interruption may leave .bcf.tmp.* files, never a partial
# published BCF. The parent handles failures after successful publication.
write_bcf() (
    set -euo pipefail
    local output="$1" temp index_published=false
    shift
    if [[ -e "$output" || -L "$output" ]]; then
        pipeline_error "Refusing to overwrite existing BCF: $output"
        return 1
    fi
    temp=$(mktemp "${output%.bcf}.tmp.XXXXXXXX.bcf") || return 1
    cleanup_bcf() {
        local status=$?
        if (( status != 0 )); then
            if [[ -f "$temp" ]]; then
                if mv -f -- "$temp" "${output}.ERROR"; then
                    printf 'Failed BCF retained: %s.ERROR\n' "$output" >&2
                else
                    printf 'ERROR: Could not rename failed temporary BCF: %s\n' "$temp" >&2
                fi
            fi
            if [[ "$index_published" == true && ! -e "$output" ]]; then
                rm -f -- "${output}.csi" || true
            fi
        fi
        rm -f -- "${temp}.csi" "${temp}.tbi" || true
        return "$status"
    }
    trap cleanup_bcf EXIT
    trap 'exit 130' INT
    trap 'exit 143' TERM
    trap 'exit 129' HUP
    "$@" > "$temp" || return 1
    bcftools index -f -c "$temp" || return 1
    validate_bcf "$temp" || { pipeline_error "Empty or invalid BCF: $output"; return 1; }
    # Publish the index first; the final BCF rename is the commit point.
    rm -f -- "${output}.csi" "${output}.tbi" || return 1
    index_published=true
    mv -f -- "${temp}.csi" "${output}.csi" || return 1
    mv -f -- "$temp" "$output" || return 1
)

# Recalculate genotype-dependent INFO annotations on a binary stream.
# Use after masking or sample removal, when writing the next branch.
# Do not rely on old INFO/DP as a substitute for called-genotype mean DP.
refresh_info_tags() {
    bcftools +fill-tags "$1" -Ou -- -t AC,AN,AF,MAF,NS,F_MISSING
}

# Native comprehensive statistics (including PSC sample counts).
# Useful for quick candidate summaries when diploid, fully called/missing GT
# assumptions have been verified. Exact GT-based counts below are the reference.
extract_native_stats() (
    set -euo pipefail
    local input="$1" output="$2" tmp
    tmp=$(mktemp "${output}.tmp.XXXXXXXX")
    trap 'rm -f -- "$tmp"' EXIT
    bcftools stats -s - "$input" > "$tmp" || return 1
    mv -f -- "$tmp" "$output"
)

# Convert native PSC rows to sample counts for diploid biallelic SNP data.
# The native nMissing convention may differ for partially missing genotypes.
# Require all sample counts to account for the known number of records.
# Output: INDV N_SNP N_CALLED N_MISSING F_MISS N_HOM_REF N_HET N_HOM_ALT
native_sample_counts() {
    LC_ALL=C awk -F '\t' -v n="$2" 'BEGIN{OFS="\t"; print "INDV","N_SNP","N_CALLED","N_MISSING","F_MISS","N_HOM_REF","N_HET","N_HOM_ALT"}
        $1=="PSC" {
            if(NF<14 || $12!=0 || $13!=0 || $4+$5+$6+$14!=n) {bad=1; next}
            called=$4+$5+$6; printf "%s\t%d\t%d\t%d\t%s\t%d\t%d\t%d\n",$3,n,called,$14,(n?sprintf("%.12g",$14/n):"NA"),$4,$6,$5; k++
        }
        END{if(bad || !k) exit 2}' "$1"
}

# ==============================================================================
# 02. STATISTICAL AND MATHEMATICAL FUNCTIONS
# ============================================================================== 

# Extract exact GT counts, optional GQ/DP distributions, and optional site stats
# in ONE query pass. The query has no repeated sample-name text and AWK never
# splits VCF FORMAT strings. Supports diploid GT, including multiallelic input.
# A partial GT is missing; only fully called GT contributes to GQ/DP histograms.
# Modes: GT, GQ, DP, BOTH. Fourth arg: true to produce per-site statistics.
# Output prefix:
#   .samples.tsv  one row/sample (counts, means, missing FORMAT counts)
#   .gq.tsv / .dp.tsv  INDV VALUE COUNT, numeric called GT only, sorted
#   .sites.tsv  optional CHROM POS REF ALT N_CALLED N_MISSING F_MISS
#              AN MAC MAF MEAN_DP (MAC/MAF undefined for multiallelic)
# DP/GQ means are NA if not requested or no numeric observations.
extract_genotype_stats() (
    set -euo pipefail
    local input="$1" prefix="$2" mode="${3:-BOTH}" sites="${4:-false}"
    local work fmt gq=0 dp=0 fields=1
    case "$mode" in GT) ;; GQ) gq=1 ;; DP) dp=1 ;; BOTH) gq=1; dp=1 ;; *) pipeline_error "Unknown extraction mode: $mode"; return 1 ;; esac
    [[ "$sites" == true || "$sites" == false ]] || return 1
    work=$(mktemp -d "${prefix}.tmp.XXXXXXXX")
    trap 'rm -rf -- "$work"' EXIT
    bcftools query -l "$input" > "$work/names" || return 1
    [[ -s "$work/names" ]] || return 1
    fmt='%CHROM\t%POS\t%REF\t%ALT[\t%GT'
    if ((gq)); then fmt+='\t%GQ'; fields=$((fields+1)); fi
    if ((dp)); then fmt+='\t%DP'; fields=$((fields+1)); fi
    fmt+=']\n'
    if ! bcftools query -f "$fmt" "$input" |
        LC_ALL=C awk -F '\t' -v OFS='\t' -v work="$work" -v stride="$fields" -v useq="$gq" -v used="$dp" -v sites="$sites" '
        function valid(x) {return x~/^[0-9]+(\.[0-9]+)?$/}
        function ratio(a,b) {return b?sprintf("%.12g",a/b):"NA"}
        BEGIN {
            while((getline s < (work "/names"))>0) name[++n]=s
            close(work "/names")
            if(sites=="true") print "CHROM","POS","REF","ALT","N_CALLED","N_MISSING","F_MISS","AN","MAC","MAF","MEAN_DP" > (work "/sites")
        }
        {
            if(NF!=4+n*stride) {bad=1; exit 2}
            records++; sc=an=alt=ds=dn=0
            for(i=1;i<=n;i++) {
                k=5+(i-1)*stride; gt=$k
                if(gt=="." || gt~/\./) {missing[i]++; continue}
                if(gt!~/^[0-9]+[\/|][0-9]+$/) {bad=1; exit 2}
                split(gt,a,/[\/|]/); sc++; called[i]++; an+=2; alt+=(a[1]!=0)+(a[2]!=0)
                if(a[1]!=a[2]) het[i]++; else if(a[1]==0) homref[i]++; else homalt[i]++
                if(useq) {
                    q=$(++k)
                    if(valid(q)) {q+=0; qn[i]++; qs[i]+=q; qhist[i,q]++} else qm[i]++
                }
                if(used) {
                    d=$(++k)
                    if(valid(d)) {d+=0; dcount[i]++; dsum[i]+=d; dhist[i,d]++; dn++; ds+=d} else dm[i]++
                }
            }
            if(sites=="true") {
                mac=maf="NA"
                if(an && $4!~/,/ && $4!=".") {mac=(alt<an-alt?alt:an-alt); maf=ratio(mac,an)}
                print $1,$2,$3,$4,sc,n-sc,ratio(n-sc,n),an,mac,maf,ratio(ds,dn) > (work "/sites")
            }
        }
        END {
            if(bad) {print "Invalid sample-field count or non-diploid called GT" > "/dev/stderr"; exit 2}
            print "INDV","N_SNP","N_CALLED","N_MISSING","F_MISS","N_HOM_REF","N_HET","N_HOM_ALT","HET_PROP","N_GQ","N_MISSING_GQ","MEAN_GQ","N_DP","N_MISSING_DP","MEAN_DP" > (work "/samples")
            for(i=1;i<=n;i++) print name[i],records+0,called[i]+0,missing[i]+0,ratio(missing[i],records),homref[i]+0,het[i]+0,homalt[i]+0,ratio(het[i],called[i]),(useq?qn[i]+0:"NA"),(useq?qm[i]+0:"NA"),ratio(qs[i],qn[i]),(used?dcount[i]+0:"NA"),(used?dm[i]+0:"NA"),ratio(dsum[i],dcount[i]) > (work "/samples")
            if(useq) for(key in qhist) {split(key,a,SUBSEP); print name[a[1]],a[2],qhist[key] > (work "/gq")}
            if(used) for(key in dhist) {split(key,a,SUBSEP); print name[a[1]],a[2],dhist[key] > (work "/dp")}
        }'; then
        pipeline_error "Genotype statistics extraction failed: $input"; return 1
    fi
    local tag
    for tag in gq dp; do
        if [[ "$tag" == gq && "$gq" == 0 || "$tag" == dp && "$dp" == 0 ]]; then continue; fi
        {
            printf 'INDV\tVALUE\tCOUNT\n'
            if [[ -f "$work/$tag" ]]; then LC_ALL=C sort -t $'\t' -k1,1 -k2,2g "$work/$tag"; fi
        } > "$work/${tag}.tsv" || return 1
    done
    mv -f -- "$work/samples" "${prefix}.samples.tsv" || return 1
    if [[ "$sites" == true ]]; then mv -f -- "$work/sites" "${prefix}.sites.tsv" || return 1; fi
    for tag in gq dp; do
        if [[ -f "$work/${tag}.tsv" ]]; then mv -f -- "$work/${tag}.tsv" "${prefix}.${tag}.tsv" || return 1; fi
    done
)

# Aggregate the exact sample-count table (native or query-derived).
# Output: N_SNP N_IND N_CELLS N_CALLED N_MISSING F_MISS (one data row).
aggregate_sample_counts() {
    LC_ALL=C awk -F '\t' 'NR==1{next} {if(k && $2!=n) bad=1; n=$2; k++; c+=$3; m+=$4; if($3+$4!=$2) bad=1}
        END{if(bad || !k) exit 2; printf "%d\t%d\t%.0f\t%.0f\t%.0f\t%s\n",n,k,n*k,c,m,(n*k?sprintf("%.12g",m/(n*k)):"NA")}' "$1"
}

# Collapse an INDV VALUE COUNT histogram into VALUE COUNT, or select one sample.
# Numeric sort; no genotype matrix or uncompressed VCF written to disk.
pool_distribution() (
    set -o pipefail
    LC_ALL=C awk -F '\t' -v OFS='\t' -v sample="${2:-}" 'NR>1 && (sample=="" || $1==sample){f[$2]+=$3} END{for(v in f) print v,f[v]}' "$1" |
        LC_ALL=C sort -t $'\t' -k1,1g
)

# Convert raw numeric values (one per line) to VALUE COUNT, sorted.
value_distribution() (
    set -o pipefail
    LC_ALL=C awk '($1~/^[0-9]+(\.[0-9]+)?([eE][+-]?[0-9]+)?$/){f[sprintf("%.16g",$1+0)]++} END{for(v in f) printf "%.16g\t%.0f\n",v,f[v]}' "$1" |
        LC_ALL=C sort -t $'\t' -k1,1g
)

# Weighted quantiles, R type 7 (linear interpolation), without expanding counts.
# Arguments: distribution file, one or more percentile values (0..100).
# Output: PERCENTILE VALUE. NA for empty distributions.
weighted_quantiles() (
    set -o pipefail
    local file="$1"; shift
    LC_ALL=C sort -t $'\t' -k1,1g "$file" |
        LC_ALL=C awk -v p="$*" 'function at(rank, i){for(i=1;i<=k;i++) if(c[i]>=rank) return v[i]; return v[k]}
        $2>0 {v[++k]=$1+0; n+=$2; c[k]=n}
        END {np=split(p,a," "); for(j=1;j<=np;j++) {
            if(a[j]!~/^[0-9]+(\.[0-9]+)?$/ || a[j]>100) exit 2
            if(!n){printf "%s\tNA\n",a[j];continue}
            h=1+(n-1)*a[j]/100; lo=int(h); hi=(lo<n?lo+1:lo)
            printf "%s\t%.16g\n",a[j],at(lo)+(h-lo)*(at(hi)-at(lo))
        }}'
)

weighted_mean() {
    LC_ALL=C awk '$2>0 {n+=$2;s+=$1*$2} END{if(n) printf "%.12g\n",s/n; else print "NA"}' "$1"
}

weighted_median() ( set -o pipefail; weighted_quantiles "$1" 50 | cut -f2; )

# Upper modified Z-score cutoff. mode: raw or log2 (positive values only).
# Output: MEDIAN MAD CUTOFF (median and MAD on analysis scale, cutoff original).
# MAD=0: no meaningful modified Z-score cutoff; return NA, not an auto choice.
robust_upper_cutoff() (
    set -euo pipefail
    local input="$1" mode="${2:-raw}" z="${3:-${MAD_Z:-3.5}}" work med mad
    [[ "$mode" == raw || "$mode" == log2 ]] || return 1
    work=$(mktemp -d); trap 'rm -rf -- "$work"' EXIT
    LC_ALL=C awk -v mode="$mode" '($2>0 && (mode=="raw" || $1>0)){printf "%.16g\t%.0f\n",(mode=="log2"?log($1)/log(2):$1),$2}' "$input" > "$work/x"
    med=$(weighted_median "$work/x") || return 1
    if [[ "$med" == NA ]]; then printf 'NA\tNA\tNA\n'; return; fi
    LC_ALL=C awk -v m="$med" '{d=$1-m; if(d<0)d=-d; printf "%.16g\t%.0f\n",d,$2}' "$work/x" > "$work/dev"
    mad=$(weighted_median "$work/dev") || return 1
    LC_ALL=C awk -v m="$med" -v d="$mad" -v z="$z" -v mode="$mode" 'BEGIN{if(d<=1e-12){printf "%.12g\t%.12g\tNA\n",m,d;exit} t=m+z*d/0.67449;printf "%.12g\t%.12g\t%.12g\n",m,d,(mode=="log2"?2^t:t)}'
)

# Normalized endpoint-chord elbow. Input: threshold metric (sorted internally).
# Shape: convex (below chord: loss or decreasing dropout), concave (above chord:
# retention). Output: threshold and signed distance. Ties favor smaller t.
# A flat/degenerate curve has no defined normalization; returns NA rather than
# inventing a cutoff. A linear non-flat curve still returns an interior point.
calculate_elbow() (
    set -o pipefail
    local shape="${2:-convex}"
    [[ "$shape" == convex || "$shape" == concave ]] || return 1
    LC_ALL=C sort -t $'\t' -k1,1g "$1" |
        LC_ALL=C awk -v shape="$shape" '
        NF>=2 && $2!="NA" {x[++n]=$1+0;y[n]=$2+0}
        END{if(n<3 || x[n]==x[1] || y[n]==y[1]){print "NA\tNA";exit}
            lo=(y[1]<y[n]?y[1]:y[n]); hi=(y[1]>y[n]?y[1]:y[n]); best=-1e100
            for(i=2;i<n;i++) {
                xx=(x[i]-x[1])/(x[n]-x[1]); yy=(y[i]-lo)/(hi-lo)
                line=(y[1]<y[n]?xx:1-xx); d=(shape=="convex"?line-yy:yy-line)/sqrt(2)
                if(d>best+1e-12){best=d; t=x[i]}
            }
            printf "%.12g\t%.12g\n",t,best
        }'
)

# Empirical percentage newly masked for integer thresholds, from exact called
# genotype distribution. missing_numeric = called GT with absent GQ/DP;
# included in loss for every enabled threshold, as agreed for this redesign.
masking_curve() {
    LC_ALL=C awk -v lo="$2" -v hi="$3" -v absent="${4:-0}" '
        BEGIN{if(lo<0||hi<lo||lo!=int(lo)||hi!=int(hi)||hi-lo>100000){bad=1;exit 2}}
        {v=$1+0; n+=$2; first=int(v)+1; if(first<=lo)initial+=$2;else if(first<=hi)f[first]+=$2}
        END{if(bad)exit 2;n+=absent;loss=absent+initial;for(t=lo;t<=hi;t++) {loss+=f[t];printf "%d\t%s\n",t,(n?sprintf("%.12g",100*loss/n):"NA")}}' "$1"
}

nominal_gq_error() { LC_ALL=C awk -v q="$1" 'BEGIN{printf "%.12g\n",100*10^(-q/10)}'; }
allelic_dropout() { LC_ALL=C awk -v d="$1" -v p="${2:-${DP_ALLELE_BALANCE:-0.5}}" 'BEGIN{if(d<1||p<0||p>1)exit 1;printf "%.12g\n",100*(p^d+(1-p)^d)}'; }

# Dropout curve for every integer depth in the specified interval.
dropout_curve() {
    LC_ALL=C awk -v lo="$1" -v hi="$2" -v p="${3:-${DP_ALLELE_BALANCE:-0.5}}" 'BEGIN{if(lo<1||hi<lo||p<0||p>1)exit 1;for(d=lo;d<=hi;d++)printf "%d\t%.12g\n",d,100*(p^d+(1-p)^d)}'
}

# Site/individual retention curve from a VALUE COUNT distribution. Thresholds
# are supplied on the command line in the same units as VALUE (e.g. percent).
# Direction max retains values <= t; min retains values >= t. Output t % kept.
retention_curve() {
    local file="$1" direction="$2"; shift 2
    [[ "$direction" == max || "$direction" == min ]] || return 1
    LC_ALL=C awk -v direction="$direction" -v thresholds="$*" '
        BEGIN{k=split(thresholds,t," ")}
        {n+=$2;for(i=1;i<=k;i++)if((direction=="max" && $1<=t[i]+0)||(direction=="min" && $1>=t[i]+0))keep[i]+=$2}
        END{for(i=1;i<=k;i++)printf "%s\t%s\n",t[i],(n?sprintf("%.12g",100*keep[i]/n):"NA")}' "$file"
}

# Per-sample medians from the sorted INDV VALUE COUNT distribution.
# Samples with no numeric observations are absent here; join to the sample
# count table by INDV and report NA for those samples in final validation.
sample_distribution_medians() {
    LC_ALL=C awk -F '\t' -v OFS='\t' '
        function flush( i,r1,r2,a,b,c) {
            if(!n)return;r1=int((n+1)/2);r2=int((n+2)/2);c=0
            for(i=1;i<=k;i++){c+=f[i];if(c>=r1){a=v[i];break}}
            c=0;for(i=1;i<=k;i++){c+=f[i];if(c>=r2){b=v[i];break}}
            printf "%s\t%.12g\n",sample,(a+b)/2
        }
        BEGIN{print "INDV","MEDIAN"}
        NR>1{if($1!=sample){flush();sample=$1;n=k=0}v[++k]=$2+0;f[k]=$3;n+=$3}
        END{flush()}' "$1"
}

# Gap detection in sorted individual missingness (%). Input: one value/line.
# Require at least 5% (and 2 samples) on both sides by default; candidate gap
# must be >=3 times median positive adjacent gap. These are advisory heuristics.
# Output: LOWER UPPER MIDPOINT GAP N_LOWER N_UPPER; NA if no qualifying gap.
detect_missingness_gap() (
    set -o pipefail
    LC_ALL=C sort -g "$1" | LC_ALL=C awk -v fraction="${2:-0.05}" -v multiple="${3:-3}" '
        NF && $1~/^[0-9]+(\.[0-9]+)?([eE][+-]?[0-9]+)?$/ {x[++n]=$1+0}
        END {
            for(i=1;i<n;i++) if(x[i+1]>x[i]){g[i]=x[i+1]-x[i];a[++k]=g[i]}
            for(i=2;i<=k;i++){v=a[i];j=i-1;while(j>=1&&a[j]>v){a[j+1]=a[j];j--}a[j+1]=v}
            if(k) med=(k%2?a[(k+1)/2]:(a[k/2]+a[k/2+1])/2)
            min=int(n*fraction);if(min<n*fraction)min++;if(min<2)min=2
            for(i=min;i<=n-min;i++)if(g[i]>best && g[i]>=multiple*med){best=g[i];idx=i}
            if(!idx){print "NA\tNA\tNA\tNA\tNA\tNA";exit}
            printf "%.12g\t%.12g\t%.12g\t%.12g\t%d\t%d\n",x[idx],x[idx+1],(x[idx]+x[idx+1])/2,best,idx,n-idx
        }'
)

# Make histogram rows (LABEL COUNT), largest bin first, including empty bins.
# Bins [lower,upper), except final bin includes the upper endpoint.
# Input: numeric VALUE COUNT; min/max/bin width provided explicitly.
bin_distribution() {
    LC_ALL=C awk -v lo="$2" -v hi="$3" -v w="$4" '
        BEGIN{if(w<=0||hi<lo){bad=1;exit 1}n=int((hi-lo)/w+0.999999999);if(n<1)n=1;if(n>100000){bad=1;exit 1}}
        {if($1<lo||$1>hi){bad=1;exit 2}i=int(($1-lo)/w+1e-10);if(i>=n)i=n-1;f[i]+=$2}
        END{if(bad)exit 2;for(i=n-1;i>=0;i--){a=lo+i*w;b=a+w;if(b>hi)b=hi;printf "%.10g–%.10g\t%.0f\n",a,b,f[i]}}' "$1"
}

# Integer histogram, every value on its own row, largest first.
integer_histogram() {
    LC_ALL=C awk -v lo="$2" -v hi="$3" '{if($1<lo||$1>hi||$1!=int($1)){bad=1;exit 2}f[$1]+=$2} END{if(bad||hi<lo||hi-lo>100000)exit 2;for(i=hi;i>=lo;i--)printf "%d\t%.0f\n",i,f[i]}' "$1"
}

# ==============================================================================
# 03. PLOTTING AND OUTPUT FORMATTING
# ============================================================================== 

# Format tab-delimited tables for human-readable summaries.
print_table() {
    column -t -s $'\t' "$@"
}

# Headerless LABEL VALUE TSV. Choose an axis max >= the largest plotted value
# (1, 2, 2.5, 5, 10 times a power of ten); common scale across branch plots.
calculate_axis_max() {
    LC_ALL=C awk -F '\t' '$2!="NA" && $2+0>max{max=$2+0} END{
        if(max<=0){print 1;exit}p=1;while(max>10*p)p*=10;while(max<p)p/=10
        split("1 2 2.5 5 10",a," ");for(i=1;i<=5;i++)if(max<=p*a[i]+1e-12*p){printf "%.12g\n",p*a[i];exit}}' "$@"
}

# Render a single exactly WIDTH-column bar (including trailing spaces).
# Fractional block width is accounted for explicitly, independent of byte count.
render_bar() {
    local value="$1" axis="$2" width="${3:-${PLOT_WIDTH:-40}}" units full rem i
    local -a fraction=("" "▏" "▎" "▍" "▌" "▋" "▊" "▉")
    units=$(LC_ALL=C awk -v v="$value" -v a="$axis" -v w="$width" 'BEGIN{if(a<=0||w<1||w!=int(w)||v<0||v>a+1e-10*a)exit 1;u=int(8*w*v/a+0.5);if(u>8*w)u=8*w;print u}') || return 1
    full=$((units/8)); rem=$((units%8))
    for ((i=0;i<full;i++)); do printf '█'; done
    if ((rem)); then printf '%s' "${fraction[rem]}"; full=$((full+1)); fi
    printf '%*s' "$((width-full))" ''
}

# Plot rows without blank lines or row separators. The continuous variable is
# on the vertical axis. Numeric labels are right-aligned after the fixed-width
# plot area. Input labels should be ordinary single-column terminal text.
# Arguments: table axis_max [width] [decimal_places] [suffix] [label_width].
# A single AWK invocation renders the entire plot (not one process per bar).
plot_bars() {
    local file="$1" axis="$2" width="${3:-${PLOT_WIDTH:-40}}" decimals="${4:-3}" suffix="${5:-}" label_width="${6:-0}"
    LC_ALL=C awk -F '\t' -v a="$axis" -v w="$width" -v d="$decimals" -v suffix="$suffix" -v lw="$label_width" '
        function repeat(s,n, i,r){r="";for(i=0;i<n;i++)r=r s;return r}
        # C locale counts bytes; these are the only multi-byte label characters
        # generated by the histogram binning utility (en dash).
        function label_len(s, t){t=s;gsub(/–/,"-",t);return length(t)}
        BEGIN{if(a<=0||w<1||w!=int(w)||d<0||d!=int(d)){bad=1;exit 2}split("▏ ▎ ▍ ▌ ▋ ▊ ▉",f," ")}
        NF>=2 {label[++n]=$1;v[n]=$2;len=label_len($1);if(len>lw)lw=len
            if($2=="NA")num[n]="NA";else {if($2+0<0||$2+0>a+1e-10*a){bad=1;exit 2}num[n]=sprintf("%.*f%s",d,$2,suffix)}
            if(length(num[n])>nw)nw=length(num[n])}
        END{if(bad)exit 2;if(!n){print "(no observations)";exit}
            for(i=1;i<=n;i++){
                u=(v[i]=="NA"?0:int(8*w*v[i]/a+0.5));if(u>8*w)u=8*w
                full=int(u/8);rem=u%8;bar=repeat("█",full);if(rem){bar=bar f[rem];full++}
                printf "%s%s │%s%s  %*s\n",repeat(" ",lw-label_len(label[i])),label[i],bar,repeat(" ",w-full),nw,num[i]
            }
            printf "%s└%s\n",repeat(" ",lw+1),repeat("─",w)
            left="0" suffix;right=sprintf("%.8g%s",a,suffix);middle=sprintf("%.8g%s",a/2,suffix)
            gap1=int(w/2)-int(length(middle)/2)-length(left);gap2=w-length(right)-length(left)-gap1-length(middle)
            if(gap1>=1&&gap2>=1)printf "%s%s%s%s%s%s\n",repeat(" ",lw+2),left,repeat(" ",gap1),middle,repeat(" ",gap2),right
            else printf "%sScale: 0–%.8g%s\n",repeat(" ",lw+2),a,suffix
        }' "$file"
}

plot_histogram() { plot_bars "$1" "$2" "${3:-${PLOT_WIDTH:-40}}" 0 '' "${4:-0}"; }
plot_candidate_bars() { plot_bars "$1" "$2" "${3:-${PLOT_WIDTH:-40}}" 3 '%' "${4:-0}"; }

# The summary script supplies rows in threshold-first order (e.g. label
# 'DP 5 / GQ25'), using a common axis. No recommendation or pooling is done here.
plot_branch_comparison() { plot_candidate_bars "$@"; }

plot_section_header() {
    printf '\n%s\n' "$1"
    printf '%*s\n' "${2:-72}" '' | tr ' ' '='
}
