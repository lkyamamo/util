#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00

# Merge every voxel_output/output_*.h5 into trajectory.h5 (jet tip across frames, crater
# analysis), then record the analysis in the ledger. Submitted by from_trajectory/submit_voxel_pipeline.sh,
# which exports the variables used here and sets account, partition, memory, time and log.

# GNU time (supports -v/-o) isn't always on PATH on CARC; load it BEFORE activating the venv
# so the module's PATH change cannot shadow the venv's python.
module load gcc/13.3.0 time/1.9 >/dev/null 2>&1 || true

source "$VENV_PATH/bin/activate"

TIME_LOG="$LOG_DIR/time_merge_${SLURM_JOB_ID}.log"

TIME_BIN=$(command -v time 2>/dev/null || true)
if [ -n "$TIME_BIN" ]; then
    TIME_CMD=("$TIME_BIN" -v -o "$TIME_LOG")
else
    TIME_CMD=()
fi

"${TIME_CMD[@]}" python "$REPO_ROOT/analysis/shock/merge_h5.py" "$OUTPUT_DIR" "$FINAL_H5" \
    --initial-cutoff "$CRATER_INITIAL_CUTOFF" \
    --secondary-cutoff "$CRATER_SECONDARY_CUTOFF" \
    --sphere-y-center "$SPHERE_Y_CENTER" \
    --sphere-z-center "$SPHERE_Z_CENTER" \
    --compressed-density-threshold "$JET_COMPRESSED_DENSITY_THRESHOLD"
EXIT_CODE=$?

if [ -n "$TIME_BIN" ]; then
    MAX_RSS_KB=$(grep "Maximum resident set size" "$TIME_LOG" | awk '{print $NF}')
    echo "Peak memory usage: ${MAX_RSS_KB} KB"
else
    echo "GNU time not available — peak memory not logged (use seff/sacct after the job completes)"
fi

[ $EXIT_CODE -eq 0 ] || exit $EXIT_CODE

############################
# Ledger
############################

SIMLEDGER_PYTHON="${SIMLEDGER_PYTHON:-/apps/spack/2406/apps/linux-rocky8-x86_64_v3/gcc-13.3.0/python-3.11.9-x74mtjf/bin/python3}"
if [ -z "${TRAJ_DIR:-}" ]; then
    echo "WARNING: TRAJ_DIR is empty; not recording the analysis in the ledger" >&2
else
    "$SIMLEDGER_PYTHON" "$REPO_ROOT/jobs/ledger/bin/simledger" hook analysis --dir "$TRAJ_DIR" \
        --type voxel_shock_density --output "$FINAL_H5" \
        || echo "WARNING: ledger hook failed" >&2
fi
