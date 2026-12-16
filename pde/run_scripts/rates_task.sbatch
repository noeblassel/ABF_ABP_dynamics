#!/usr/bin/env bash
# rates_task.sbatch (Noe Blassel, December 2026)
# SLURM array task (see submit_rates.sh): line SLURM_ARRAY_TASK_ID of the run list $1
# cluster-specific defaults
#SBATCH --job-name=abf-abp-rates
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G

cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$1")
[[ -n "$line" ]] || { echo "no line $SLURM_ARRAY_TASK_ID in $1" >&2; exit 1; }
echo "task $SLURM_ARRAY_TASK_ID on $(hostname): $line"
run_scripts/run_one.sh $line
