#!/bin/bash
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=01:00:00

# One frame of the trajectory -> $OUTPUT_DIR/output_<timestep>.h5. Submitted as an array by
# submit_voxel_pipeline.sh, which exports the variables used here and sets the account,
# partition, cpus, memory, time and log path from the conf. Array task K runs line K+1 of
# $PENDING_FILE ("<frame number> <timestep>").

# GNU time (supports -v/-o) isn't always on PATH on CARC; load it BEFORE activating the venv
# so the module's PATH change cannot shadow the venv's python.
module load gcc/13.3.0 time/1.9 >/dev/null 2>&1 || true

source "$VENV_PATH/bin/activate"

read -r FRAME STEP < <(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$PENDING_FILE")
if [ -z "${FRAME:-}" ]; then
    echo "ERROR: no frame for SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID} in $PENDING_FILE" >&2
    exit 1
fi

OUT="$OUTPUT_DIR/output_${STEP}.h5"
rm -f "$OUT.tmp"
echo "Task ${SLURM_ARRAY_TASK_ID}: frame ${FRAME} (timestep ${STEP}) of ${TRAJECTORY}"

SUMMARY_LOG="$LOG_DIR/summary_${SLURM_ARRAY_JOB_ID}.log"
TIME_LOG="$LOG_DIR/time_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log"
ERR_LOG="$LOG_DIR/voxel_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.err"

TIME_BIN=$(command -v time 2>/dev/null || true)
if [ -n "$TIME_BIN" ]; then
    TIME_CMD=("$TIME_BIN" -v -o "$TIME_LOG")
else
    TIME_CMD=()
fi

"${TIME_CMD[@]}" python "$SCRIPT_DIR/voxel_analysis.py" "$TRAJECTORY" "$OUT" \
    --frame "$FRAME" --index-file "$INDEX_FILE" \
    --y-center "$Y_CENTER" --z-center "$Z_CENTER" \
    --workers "${SLURM_CPUS_PER_TASK:-1}" \
    2>"$ERR_LOG"
EXIT_CODE=$?

STDERR_CONTENT=$(cat "$ERR_LOG")
if [ ${#TIME_CMD[@]} -gt 0 ]; then
    MAX_RSS_KB=$(grep "Maximum resident set size" "$TIME_LOG" | awk '{print $NF}')
else
    MAX_RSS_KB="n/a"
fi

if [ $EXIT_CODE -ne 0 ]; then
    STATUS="ERROR (exit $EXIT_CODE)"
elif echo "$STDERR_CONTENT" | grep -qi "warning"; then
    STATUS="WARNING"
else
    STATUS="OK"
fi

TIMESTAMP=$(date '+%Y-%m-%d %H:%M:%S')
echo "${TIMESTAMP}  task=${SLURM_ARRAY_TASK_ID}  frame=${FRAME}  step=${STEP}  ${STATUS}  max_rss=${MAX_RSS_KB}KB" >> "$SUMMARY_LOG"

if [ -n "$STDERR_CONTENT" ]; then
    echo "--- stderr ---"
    echo "$STDERR_CONTENT"
    echo "--------------"
fi

exit $EXIT_CODE
