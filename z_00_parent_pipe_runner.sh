#!/usr/bin/env bash
# ==============================================================================
# ERNA RADseq filtering pipeline — BCFtools parent runner
# Bash 5.1+; run with: nohup bash z_00_parent_pipe_runner.sh > parent_runner.log 2>&1 &
#
# Child:      bash FILTER INPUT THRESHOLD OUTPUT_BCF
# Optional:   bash FILTER --prepare INPUT; bash FILTER --count INPUT THRESHOLD
# Enabled by STAGE_PREPARE; --count returns one nonnegative integer.
# Prepared data are shared via STAGE_CACHE_DIR, owned by this parent run.
# Summary:    bash SUMMARY SPECIES JOBS_TSV TMP_DIR SUMMARY_DIR
# Validation: bash VALIDATION SPECIES FINAL_BRANCHES_TSV VALIDATION_DIR
# All scripts source the config and shared functions in their own directory.
# JOBS_TSV: input_bcf, threshold, output_bcf (header included; input may be VCF).
# FINAL_BRANCHES_TSV: bcf (header included).
# Reuse: trust the exact expected .bcf filename for selected and candidate jobs.
# The user removes obsolete BCFs and their descendants after analytical changes.
# --refresh-summaries: regenerate reports for every active stage, without
# forcing existing BCFs to be regenerated. Candidate reports always refresh.
# No persistent manifest or automatic threshold selection.
# ==============================================================================
set -euo pipefail
set +m

REFRESH_SUMMARIES=false
case "${1:-}" in
    '') ;;
    --refresh-summaries) REFRESH_SUMMARIES=true; shift ;;
    *) printf 'Usage: bash %s [--refresh-summaries]\n' "${0##*/}" >&2; exit 2 ;;
esac
(( $# == 0 )) || { printf 'Usage: bash %s [--refresh-summaries]\n' "${0##*/}" >&2; exit 2; }

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="$SCRIPT_DIR/z_00_pipeline_config.sh"
source "$CONFIG_FILE"
FUNCTIONS_FILE="$SCRIPT_DIR/$FUNCTIONS_SCRIPT"
source "$FUNCTIONS_FILE"

fail() { pipeline_error "$*"; exit 1; }
note() { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }

(( BASH_VERSINFO[0] > 5 || (BASH_VERSINFO[0] == 5 && BASH_VERSINFO[1] >= 1) )) || fail 'Bash 5.1+ required.'
[[ -s "$INPUT_VCF" ]] || fail "Missing or empty input: $INPUT_VCF"
[[ "$MAX_PARALLEL_JOBS" =~ ^[1-9][0-9]*$ ]] || fail 'MAX_PARALLEL_JOBS must be a positive integer.'
((${#STAGE_IDS[@]} == ${#STAGE_SCRIPTS[@]} && ${#STAGE_IDS[@]} > 0)) || fail 'Invalid stage arrays.'
# Require explicit preparation settings so an omitted entry cannot silently
# bypass a stage's required preparation/empty-candidate handling.
[[ $(declare -p STAGE_PREPARE 2>/dev/null || true) == 'declare -A '* ]] || fail 'Declare STAGE_PREPARE as an associative array in the config.'
for stage in "${STAGE_IDS[@]}"; do
    case "${STAGE_PREPARE[$stage]:-}" in
        true|false) ;;
        *) fail "STAGE_PREPARE[$stage] must be true or false." ;;
    esac
done
command -v bcftools >/dev/null || fail 'BCFtools is not available.'
command -v setsid >/dev/null || fail 'setsid is required for child process-group cleanup.'
command -v flock >/dev/null || fail 'flock is required for preventing concurrent parent runs.'
mkdir -p "$BCF_DIR" "$STATS_DIR" "$SUMMARY_DIR" "$VALIDATION_DIR" "$TMP_DIR"

# Prevent two parent invocations from writing the same branches concurrently.
# The lock file is not pipeline state; the kernel releases the lock on exit.
exec 9>"$TMP_DIR/.parent.lock"
flock -n 9 || fail 'Another parent runner is active in this output directory.'
WORK_DIR=$(mktemp -d "$TMP_DIR/parent.XXXXXXXX")
declare -A ACTIVE=()

# A child can fail after publishing its final BCF (e.g. a post-write check).
# Quarantine that output rather than leaving an apparently completed branch.
# Temporary-file failures are handled by the shared write_bcf() function.
quarantine_output() {
    local output="$1"
    if [[ -f "$output" ]]; then
        if ! mv -f -- "$output" "${output}.ERROR"; then
            printf 'ERROR: Could not quarantine failed output: %s\n' "$output" >&2
            return 1
        fi
    fi
    rm -f -- "${output}.csi" "${output}.tbi"
}

cleanup() {
    local pid idx status
    # Stop managed process groups, including BCFtools descendants.
    for pid in "${!ACTIVE[@]}"; do
        kill -TERM -- "-$pid" 2>/dev/null || kill -TERM "$pid" 2>/dev/null || true
    done
    for pid in "${!ACTIVE[@]}"; do
        idx=${ACTIVE[$pid]}; status=0
        wait "$pid" 2>/dev/null || status=$?
        if [[ "$idx" != report ]]; then
            if (( status != 0 )) || ! validate_bcf "${JOB_OUTPUTS[idx]}"; then
                quarantine_output "${JOB_OUTPUTS[idx]}" || true
            fi
        fi
    done
    rm -rf -- "$WORK_DIR"
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
trap 'exit 129' HUP

# Shared config is sourced by the future child/summary scripts. These exported
# paths also make the directory interface explicit for subprocesses.
export CONFIG_FILE SPECIES PROJECT_DIR INPUT_VCF PIPELINE_DIR BCF_DIR STATS_DIR SUMMARY_DIR VALIDATION_DIR TMP_DIR

# A published, correctly named BCF is the user's reuse decision.
# No input, script, index or configuration timestamp comparisons are made here.
# .ERROR and temporary outputs do not match the expected filename.
reusable() {
    [[ -f "$1" ]]
}

# Run summaries/validation in a managed process group too, so cancellation of
# the parent also cancels any long-running statistical extraction.
run_report() {
    local pid status=0
    setsid --wait bash "$@" 9>&- &
    pid=$!; ACTIVE[$pid]=report
    wait "$pid" || status=$?
    unset 'ACTIVE[$pid]'
    return "$status"
}

# JOB_* arrays hold one stage's Cartesian product. RUN_JOBS holds the indices
# requiring execution. Every job gets a private log; successful logs are removed.
run_stage_jobs() {
    local child="$1" next=0 failed=0 pid idx status finished log
    local total=${#RUN_JOBS[@]}
    while (( next < total || ${#ACTIVE[@]} > 0 )); do
        while (( next < total && ${#ACTIVE[@]} < MAX_PARALLEL_JOBS )); do
            idx=${RUN_JOBS[next]}; log=${JOB_LOGS[idx]}
            # Only missing branches are scheduled. Remove orphaned indexes.
            rm -f -- "${JOB_OUTPUTS[idx]}.csi" "${JOB_OUTPUTS[idx]}.tbi" || return 1
            setsid --wait bash "$child" "${JOB_INPUTS[idx]}" "${JOB_THRESHOLDS[idx]}" \
                "${JOB_OUTPUTS[idx]}" > "$log" 2>&1 9>&- &
            pid=$!; ACTIVE[$pid]=$idx
            next=$((next+1))
        done
        # Poll explicitly tracked PIDs and wait individually. Bash may already
        # have reaped a fast job before wait -n is called; explicit wait retains
        # its exit status and avoids losing completed jobs in that race.
        finished=0
        for pid in "${!ACTIVE[@]}"; do
            if kill -0 "$pid" 2>/dev/null; then continue; fi
            idx=${ACTIVE[$pid]}; log=${JOB_LOGS[idx]}; status=0
            wait "$pid" || status=$?
            unset 'ACTIVE[$pid]'
            finished=1
            if (( status == 0 )) && ! validate_bcf "${JOB_OUTPUTS[idx]}"; then
                status=1
                printf '\nOutput BCF failed validation.\n' >> "$log"
            fi
            if (( status != 0 )); then
                failed=$((failed+1))
                quarantine_output "${JOB_OUTPUTS[idx]}" || printf 'Inspect the failed output before rerunning.\n' >&2
                printf '\nERROR: Job failed (exit %s): %s\nLog: %s\n' "$status" "${JOB_OUTPUTS[idx]}" "$log" >&2
                tail -n 50 -- "$log" >&2 || true
            else
                rm -f -- "$log"
                note "Completed ${JOB_OUTPUTS[idx]##*/}"
            fi
        done
        if (( ! finished && ${#ACTIVE[@]} > 0 )); then sleep 0.2; fi
    done
    (( failed == 0 ))
}

BRANCHES=("$INPUT_VCF")
note "$SPECIES filtering pipeline — maximum $MAX_PARALLEL_JOBS concurrent jobs"
printf 'Input:  %s\nOutput: %s\n' "$INPUT_VCF" "$PIPELINE_DIR"

for stage_index in "${!STAGE_IDS[@]}"; do
    stage=${STAGE_IDS[stage_index]}
    stage_num=$(printf '%02d' "$((stage_index+1))")
    child="$SCRIPT_DIR/${STAGE_SCRIPTS[stage_index]}"
    summary="${child%.sh}_summary.sh"
    [[ -v 'SELECTED[$stage]' ]] || fail "Missing SELECTED[$stage]."
    selection=${SELECTED[$stage]}
    checkpoint=false
    case "$selection" in
        false) note "Stage $stage_num ($stage): skipped"; continue ;;
        true) [[ "$stage" == bi ]] || fail "Only bi accepts true."; thresholds=('') ;;
        '')
            [[ "$stage" != bi ]] || fail 'bi must be true or false.'
            expanded=$(expand_range "${CANDIDATE_RANGE[$stage]:-}") || fail "Invalid range for $stage."
            mapfile -t thresholds <<< "$expanded"
            checkpoint=true ;;
        *)
            [[ "$stage" != bi ]] || fail 'bi must be true or false.'
            read -r -a thresholds <<< "$selection" ;;
    esac
    ((${#thresholds[@]} > 0)) || fail "No thresholds for $stage."
    for threshold in "${thresholds[@]}"; do validate_threshold "$stage" "$threshold" || fail "Invalid selection for $stage."; done
    [[ -f "$child" ]] || fail "Missing filter: $child"
    [[ -f "$summary" ]] || fail "Missing summary script: $summary"

    # Each active stage has its own run-scoped cache; skipped stages do no work.
    export STAGE_CACHE_DIR="$WORK_DIR/$stage"
    report_id=$stage; [[ "$stage" != bi ]] || report_id=biallelic
    report="$SUMMARY_DIR/y_${stage_num}_${report_id}.summary.txt"

    JOB_INPUTS=(); JOB_THRESHOLDS=(); JOB_OUTPUTS=(); JOB_LOGS=(); RUN_JOBS=()
    declare -A seen=()
    jobs_tsv="$WORK_DIR/${stage}.jobs.tsv"
    printf 'input_bcf\tthreshold\toutput_bcf\n' > "$jobs_tsv"
    for input in "${BRANCHES[@]}"; do
        for threshold in "${thresholds[@]}"; do
            name=$(make_output_name "$input" "$stage" "$threshold") || fail 'Cannot generate branch name.'
            output="$BCF_DIR/$name"
            # Equivalent numeric thresholds (e.g. 25 and 25.0) share one branch.
            [[ ! -v 'seen[$output]' ]] || continue
            seen[$output]=1
            idx=${#JOB_OUTPUTS[@]}
            JOB_INPUTS+=("$input"); JOB_THRESHOLDS+=("$threshold"); JOB_OUTPUTS+=("$output")
            JOB_LOGS+=("$TMP_DIR/$name.log")
            printf '%s\t%s\t%s\n' "$input" "$threshold" "$output" >> "$jobs_tsv"
            if ! reusable "$output"; then
                RUN_JOBS+=("$idx")
            fi
        done
    done
    unset seen
    # Reporting is independent of BCF reuse. Preserve prior selected-stage
    # reports by default; refresh them explicitly, when missing, or after
    # generating new branches. Candidate checkpoints always refresh.
    needs_report=false
    if [[ "$REFRESH_SUMMARIES" == true || "$checkpoint" == true || ${#RUN_JOBS[@]} -gt 0 || ! -s "$report" ]]; then
        needs_report=true
    fi

    zero_jobs=0
    if [[ "${STAGE_PREPARE[$stage]}" == true && "$needs_report" == true ]]; then
        mkdir -p "$STAGE_CACHE_DIR"
        for input in "${BRANCHES[@]}"; do
            run_report "$child" --prepare "$input" || fail "Preparation failed for $stage: $input"
        done
        # Count only missing outputs. A preparation result must never delete
        # or invalidate an existing correctly named BCF. The summary may still
        # report a discrepancy if the user retained an obsolete file.
        nonempty_jobs=()
        for idx in "${RUN_JOBS[@]}"; do
            run_report "$child" --count "${JOB_INPUTS[idx]}" "${JOB_THRESHOLDS[idx]}" > "$WORK_DIR/count.txt" || fail "Retention calculation failed for $stage."
            retained=$(cat "$WORK_DIR/count.txt")
            [[ "$retained" =~ ^(0|[1-9][0-9]*)$ ]] || fail "Invalid retention count for $stage: $retained"
            if [[ "$retained" == 0 ]]; then
                [[ "$checkpoint" == true ]] || fail "Selected threshold ${JOB_THRESHOLDS[idx]} produces an empty dataset in $stage: ${JOB_INPUTS[idx]}"
                zero_jobs=$((zero_jobs+1))
                # There is no BCF for this candidate; clear only orphan indexes.
                rm -f -- "${JOB_OUTPUTS[idx]}.csi" "${JOB_OUTPUTS[idx]}.tbi"
                note "Empty candidate: ${JOB_OUTPUTS[idx]##*/} (report only)"
            else
                nonempty_jobs+=("$idx")
            fi
        done
        RUN_JOBS=("${nonempty_jobs[@]}")
    fi
    phase=selected; [[ "$checkpoint" == false ]] || phase=candidates
    empty_note=""; if ((zero_jobs)); then empty_note="; $zero_jobs empty candidates"; fi
    note "Stage $stage_num ($stage): $phase; ${#JOB_OUTPUTS[@]} branches, ${#RUN_JOBS[@]} to generate, $((${#JOB_OUTPUTS[@]}-${#RUN_JOBS[@]}-zero_jobs)) reused$empty_note"
    run_stage_jobs "$child" || fail "Stage $stage had failed jobs; remaining candidates were attempted. See logs in $TMP_DIR."

    if [[ "$needs_report" == true ]]; then
        note "Stage $stage_num ($stage): generating summary"
        run_report "$summary" "$SPECIES" "$jobs_tsv" "$TMP_DIR" "$SUMMARY_DIR" || fail "Summary failed for $stage."
    else
        note "Stage $stage_num ($stage): preserving existing summary"
    fi
    if [[ "$checkpoint" == true ]]; then
        note "Candidate evaluation complete. Review $report, edit SELECTED[$stage], and rerun."
        exit 0
    fi
    BRANCHES=("${JOB_OUTPUTS[@]}")
done

# All filters are selected or skipped. Validate every final branch together.
final_tsv="$WORK_DIR/final_branches.tsv"
printf 'bcf\n' > "$final_tsv"
for input in "${BRANCHES[@]}"; do printf '%s\n' "$input" >> "$final_tsv"; done
[[ -f "$SCRIPT_DIR/$VALIDATION_SCRIPT" ]] || fail "Missing validation script: $VALIDATION_SCRIPT"
note "Filtering complete: ${#BRANCHES[@]} final branch(es)."
printf '  %s\n' "${BRANCHES[@]}"
run_report "$SCRIPT_DIR/$VALIDATION_SCRIPT" "$SPECIES" "$final_tsv" "$VALIDATION_DIR" || fail 'Final validation failed.'
note 'Pipeline complete.'
