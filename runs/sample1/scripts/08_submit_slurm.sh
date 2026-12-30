#!/usr/bin/env bash
set -euo pipefail

# Stage 8: HPC Slurm array submission generator for GROMACS & LAMMPS replicates.
# Usage:
#   bash scripts/08_submit_slurm.sh [options]
# Options:
#   --partition <name>     Slurm partition (default: gpu)
#   --gpus <n>             GPUs per replicate task (default: 1)
#   --cpus <n>             CPUs per replicate task (default: 8)
#   --time <HH:MM:SS>      Walltime per task (default: 24:00:00)
#   --account <acct>       Optional Slurm billing account
#   --engine <type>        gromacs | lammps | both (default: both)
#   --smoke-test           Pass --smoke-test to each replicate script
#   --force                Pass --force to each replicate script
#   --dry-run              Write results/submit_array.sbatch without calling sbatch

PARTITION="gpu"
GPUS="1"
CPUS="8"
WALLTIME="24:00:00"
ACCOUNT=""
ENGINE="both"
MD_FLAGS=""
DRY_RUN=false

while [ "$#" -gt 0 ]; do
  case "$1" in
    --partition) PARTITION="$2"; shift 2 ;;
    --gpus) GPUS="$2"; shift 2 ;;
    --cpus) CPUS="$2"; shift 2 ;;
    --time) WALLTIME="$2"; shift 2 ;;
    --account) ACCOUNT="$2"; shift 2 ;;
    --engine) ENGINE="$2"; shift 2 ;;
    --smoke-test) MD_FLAGS="$MD_FLAGS --smoke-test"; shift ;;
    --force) MD_FLAGS="$MD_FLAGS --force"; shift ;;
    --dry-run) DRY_RUN=true; shift ;;
    *) echo "Unknown option: $1" >&2; exit 1 ;;
  esac
done

mkdir -p results/slurm_logs
JOB_LIST="results/slurm_jobs.txt"
: > "$JOB_LIST"

if [ "$ENGINE" = "gromacs" ] || [ "$ENGINE" = "both" ]; then
  for s in results/md/*/rep_*/run_md.sh; do
    [ -f "$s" ] && echo "$(pwd)/$s" >> "$JOB_LIST"
  done
fi
if [ "$ENGINE" = "lammps" ] || [ "$ENGINE" = "both" ]; then
  for s in results/md_lammps/*/rep_*/run_lammps.sh; do
    [ -f "$s" ] && echo "$(pwd)/$s" >> "$JOB_LIST"
  done
fi

NUM_JOBS=$(wc -l < "$JOB_LIST" | tr -d ' ')
if [ "$NUM_JOBS" -eq 0 ]; then
  echo "[Slurm] No replicate scripts found. Run 'bash run_pipeline.sh --skip-md' first."
  exit 1
fi

SBATCH_FILE="results/submit_array.sbatch"
{
  echo "#!/usr/bin/env bash"
  echo "#SBATCH --job-name=sample1"
  echo "#SBATCH --partition=$PARTITION"
  echo "#SBATCH --cpus-per-task=$CPUS"
  [ "$GPUS" != "0" ] && echo "#SBATCH --gres=gpu:$GPUS"
  echo "#SBATCH --time=$WALLTIME"
  [ -n "$ACCOUNT" ] && echo "#SBATCH --account=$ACCOUNT"
  echo "#SBATCH --array=1-$NUM_JOBS"
  echo "#SBATCH --output=results/slurm_logs/%x_%A_%a.out"
  echo "#SBATCH --error=results/slurm_logs/%x_%A_%a.err"
  echo ""
  echo "JOB_LIST='$JOB_LIST'"
  echo "NUM_JOBS='$NUM_JOBS'"
  echo "MD_FLAGS='$MD_FLAGS'"
  cat << 'SBEOF'
set -euo pipefail
JOB_SCRIPT=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$JOB_LIST")
echo "[Slurm] Task ${SLURM_ARRAY_TASK_ID}/$NUM_JOBS -> $JOB_SCRIPT"
cd "$(dirname "$JOB_SCRIPT")"
bash "$(basename "$JOB_SCRIPT")" $MD_FLAGS
SBEOF
} > "$SBATCH_FILE"

echo "[Slurm] Generated $SBATCH_FILE covering $NUM_JOBS replicate jobs ($JOB_LIST)."
if [ "$DRY_RUN" = "true" ] || ! command -v sbatch >/dev/null 2>&1; then
  echo "[Slurm] Preview / dry-run mode (sbatch not invoked):"
  cat "$SBATCH_FILE"
else
  sbatch "$SBATCH_FILE"
fi
