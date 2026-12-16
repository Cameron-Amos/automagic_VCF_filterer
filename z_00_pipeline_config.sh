#!/usr/bin/env bash
# ==============================================================================
# ERNA RADseq filtering pipeline — configuration
# Source this file from z_00_parent_pipe_runner.sh.
#
# nohup bash z_00_parent_pipe_runner.sh > parent_runner.log 2>&1 &
# tail -f parent_runner.log
# ==============================================================================

# ------------------------------------------------------------------------------
# 01. PROJECT SETTINGS
# ------------------------------------------------------------------------------

SPECIES="ERNA"
PROJECT_DIR="/home/camos/ERNA_pyramid"
INPUT_VCF="${PROJECT_DIR}/stacks_output/populations.snps.vcf"
PIPELINE_DIR="${PROJECT_DIR}/stacks_output/filtering_pipeline"

BCF_DIR="${PIPELINE_DIR}/bcf"
STATS_DIR="${PIPELINE_DIR}/statistics"
SUMMARY_DIR="${PIPELINE_DIR}/summaries"
VALIDATION_DIR="${PIPELINE_DIR}/validation"
TMP_DIR="${PIPELINE_DIR}/tmp"

MAX_PARALLEL_JOBS=10

# Plot and recommendation settings (advisory only).
PLOT_WIDTH=40                  # Horizontal bar width, in characters
MISSINGNESS_BIN_WIDTH=5         # Percentage points per histogram bin
MAD_Z=3.5                       # Upper modified Z-score cutoff
DP_ALLELE_BALANCE=0.5           # Theoretical diploid read-sampling model
DEPTH_PERCENTILES=(95 99 99.5)

# ------------------------------------------------------------------------------
# 02. FILTER SELECTION AND CANDIDATE RANGES
# ------------------------------------------------------------------------------

# SELECTED values:
#   "true"  : run a threshold-independent filter (bi only).
#   "false" : skip this stage; pass the input branches through unchanged.
#   ""      : evaluate candidates, write summaries, and stop for manual selection.
#   "25"    : apply the specified threshold and continue.
#   "20 25" : apply both thresholds to every incoming branch and continue.
#
# Multiple selected thresholds produce all combinations across stages.
# Selected thresholds need not be members of the candidate range.
# If all stages are selected or skipped, run through final validation.
# No recommendation is ever selected automatically.
# Existing expected BCF filenames are reused in either mode.
# Remove obsolete BCFs and their descendants manually after analytical changes.

declare -A SELECTED=()
SELECTED[bi]="true"
SELECTED[gq]="25"
SELECTED[min_dp]="2 4"
SELECTED[i_miss]="40 50 60"
SELECTED[s_miss]=""
SELECTED[maf]="false"
SELECTED[max_m_dp]=""

# Candidate ranges: START:END:INCREMENT (inclusive when on the grid).
# GQ is Phred-scaled; depth thresholds are in reads.
# Missingness thresholds are maximum percentages (20 means 20% missing).
# MAF is a minimum allele frequency expressed as a fraction (0.05 means 5%).
# Biallelic filtering has no numerical threshold.

declare -A CANDIDATE_RANGE=()
CANDIDATE_RANGE[gq]="10:35:5"
CANDIDATE_RANGE[min_dp]="2:8:1"
CANDIDATE_RANGE[i_miss]="10:70:10"
CANDIDATE_RANGE[s_miss]="5:40:5"
CANDIDATE_RANGE[maf]="0.01:0.05:0.01"
CANDIDATE_RANGE[max_m_dp]="10:50:5"

# ------------------------------------------------------------------------------
# 03. PIPELINE STRUCTURE
# ------------------------------------------------------------------------------

# Execution order is defined here, not by the associative array ordering.
STAGE_IDS=(
    bi
    gq
    min_dp
    i_miss
    s_miss
    maf
    max_m_dp
)

# Filtering scripts correspond positionally to STAGE_IDS.
# The parent derives each summary script by appending _summary before .sh.
STAGE_SCRIPTS=(
    z_01_biallelic.sh
    z_02_gq.sh
    z_03_minimum_depth.sh
    z_04_individual_missingness.sh
    z_05_site_missingness.sh
    z_06_maf.sh
    z_07_maximum_mean_depth.sh
)

# Stages that prepare shared statistics and count retained records/samples
# before generating missing candidates. Every stage must have an entry.
declare -A STAGE_PREPARE=()
STAGE_PREPARE[bi]="false"
STAGE_PREPARE[gq]="false"
STAGE_PREPARE[min_dp]="false"
STAGE_PREPARE[i_miss]="true"
STAGE_PREPARE[s_miss]="true"
STAGE_PREPARE[maf]="true"
STAGE_PREPARE[max_m_dp]="true"

FUNCTIONS_SCRIPT="z_00_pipeline_functions.sh"
VALIDATION_SCRIPT="z_08_final_validation.sh"
