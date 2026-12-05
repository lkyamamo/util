#!/bin/bash
# Submit the shock voxel pipeline for one single-file trajectory:
#   1. index the trajectory's frames (a job of its own when the index is missing or stale;
#      it re-runs this script when done),
#   2. one array task per frame without output (voxel_analysis.slurm),
#   3. the merge into trajectory.h5 once every task succeeded (../merge_h5.slurm).
#
# Usage: submit_voxel_pipeline.sh [--config PATH]
# Reads ./submit_voxel_pipeline.conf by default (template: submit_voxel_pipeline.conf.example
# next to this script). Everything is written under the directory you run it from.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../../.." && pwd)"
WORK_DIR="$(pwd)"
CONFIG="$WORK_DIR/submit_voxel_pipeline.conf"

while [ $# -gt 0 ]; do
    case "$1" in
        --config) CONFIG="$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"; shift 2 ;;
        -h|--help) sed -n '2,12p' "$0"; exit 0 ;;
        *) echo "ERROR: unknown argument $1" >&2; exit 1 ;;
    esac
done

if [ ! -f "$CONFIG" ]; then
    echo "ERROR: no config at $CONFIG" >&2
    echo "       cp $SCRIPT_DIR/submit_voxel_pipeline.conf.example $WORK_DIR/submit_voxel_pipeline.conf" >&2
    exit 1
fi
# shellcheck source=/dev/null
source "$CONFIG"

# --- validate ---------------------------------------------------------------------
fail=0
for var in TRAJECTORY Y_CENTER Z_CENTER \
           JET_COMPRESSED_DENSITY_THRESHOLD CRATER_INITIAL_CUTOFF CRATER_SECONDARY_CUTOFF \
           SPHERE_Y_CENTER SPHERE_Z_CENTER VENV_PATH SLURM_ACCOUNT SLURM_PARTITION WORKERS \
           VOXEL_MEM VOXEL_TIME ARRAY_LIMIT MERGE_MEM MERGE_TIME INDEX_TIME; do
    if [ -z "${!var:-}" ]; then
        echo "ERROR: $var is not set in $CONFIG" >&2
        fail=1
    fi
done
[ "$fail" -eq 0 ] || exit 1
if [ ! -f "$TRAJECTORY" ]; then
    echo "ERROR: TRAJECTORY $TRAJECTORY does not exist" >&2
    exit 1
fi
if ! awk -v v="$JET_COMPRESSED_DENSITY_THRESHOLD" 'BEGIN { exit !(v + 0 > 0) }'; then
    echo "ERROR: JET_COMPRESSED_DENSITY_THRESHOLD must be > 0 (is '$JET_COMPRESSED_DENSITY_THRESHOLD')" >&2
    exit 1
fi

OUTPUT_DIR="$WORK_DIR/voxel_output"
FINAL_H5="$WORK_DIR/trajectory.h5"
INDEX_FILE="$WORK_DIR/$(basename "$TRAJECTORY").frames"
PENDING_FILE="$WORK_DIR/pending_frames.txt"
LOG_DIR="$WORK_DIR/logs"
TRAJ_DIR="$(cd "$(dirname "$TRAJECTORY")" && pwd)"
mkdir -p "$OUTPUT_DIR" "$LOG_DIR"

SBATCH_COMMON=(--parsable --account="$SLURM_ACCOUNT" --partition="$SLURM_PARTITION" --export=ALL)

# --- 1. frame index ----------------------------------------------------------------
if [ ! -f "$INDEX_FILE" ] || [ "$TRAJECTORY" -nt "$INDEX_FILE" ]; then
    echo "Frame index missing or older than the trajectory: submitting the index job;"
    echo "it re-runs this script when the index is written."
    INDEX_JOB=$(sbatch "${SBATCH_COMMON[@]}" --ntasks=1 --cpus-per-task=1 --mem=4G \
        --time="$INDEX_TIME" --output="$LOG_DIR/index_%j.out" --chdir="$WORK_DIR" \
        --wrap="source '$VENV_PATH/bin/activate' && \
python '$SCRIPT_DIR/voxel_analysis.py' --index '$TRAJECTORY' --index-file '$INDEX_FILE.tmp' && \
mv '$INDEX_FILE.tmp' '$INDEX_FILE' && \
bash '$SCRIPT_DIR/submit_voxel_pipeline.sh' --config '$CONFIG'")
    echo "Index job ID: $INDEX_JOB"
    exit 0
fi

# --- 2. frames without output --------------------------------------------------------
: > "$PENDING_FILE"
N=0
skipped=0
while read -r STEP OFFSET LENGTH; do
    if [ -f "$OUTPUT_DIR/output_${STEP}.h5" ]; then
        skipped=$((skipped + 1))
    else
        echo "$N $STEP" >> "$PENDING_FILE"
    fi
    N=$((N + 1))
done < "$INDEX_FILE"
N_PENDING=$(wc -l < "$PENDING_FILE" | tr -d ' ')
echo "Found $N frames — $skipped already processed, $N_PENDING pending"

export REPO_ROOT SCRIPT_DIR WORK_DIR TRAJECTORY TRAJ_DIR INDEX_FILE PENDING_FILE OUTPUT_DIR \
       FINAL_H5 LOG_DIR VENV_PATH Y_CENTER Z_CENTER JET_COMPRESSED_DENSITY_THRESHOLD CRATER_INITIAL_CUTOFF \
       CRATER_SECONDARY_CUTOFF SPHERE_Y_CENTER SPHERE_Z_CENTER

submit_merge() {
    sbatch "${SBATCH_COMMON[@]}" "$@" --mem="$MERGE_MEM" --time="$MERGE_TIME" \
        --output="$LOG_DIR/merge_%j.out" "$REPO_ROOT/analysis/shock/merge_h5.slurm"
}

# --- 3. merge only -------------------------------------------------------------------
if [ "$N_PENDING" -eq 0 ]; then
    if [ -f "$FINAL_H5" ]; then
        echo "All frames processed and $FINAL_H5 exists. Nothing to do."
        exit 0
    fi
    echo "All frames processed but $FINAL_H5 does not exist — submitting the merge."
    echo "Merge job ID: $(submit_merge)"
    exit 0
fi

if [ -f "$FINAL_H5" ]; then
    echo "WARNING: $FINAL_H5 exists but frames are pending; the merge will overwrite it."
fi

# --- 2 + 3. frames, then the merge ----------------------------------------------------
echo "Submitting array 0-$((N_PENDING - 1)) (at most $ARRAY_LIMIT at once, $WORKERS workers each)"
ARRAY_JOB=$(sbatch "${SBATCH_COMMON[@]}" --array="0-$((N_PENDING - 1))%${ARRAY_LIMIT}" \
    --cpus-per-task="$WORKERS" --mem="$VOXEL_MEM" --time="$VOXEL_TIME" \
    --output="$LOG_DIR/voxel_%A_%a.out" "$SCRIPT_DIR/voxel_analysis.slurm")
if [ -z "$ARRAY_JOB" ]; then
    echo "ERROR: array job submission failed" >&2
    exit 1
fi
echo "Array job ID: $ARRAY_JOB"
echo "Merge job ID: $(submit_merge --dependency=afterok:"$ARRAY_JOB") (runs after the array completes)"
