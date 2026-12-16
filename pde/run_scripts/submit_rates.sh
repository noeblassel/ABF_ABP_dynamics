#!/usr/bin/env bash
# submit_rates.sh (Noe Blassel, December 2026)

# Usage:  SUBMIT=0 run_scripts/submit_rates.sh             (print the sbatch commands only)
#         SBATCH_ARGS="--partition=cpu" run_scripts/submit_rates.sh

cd "$(dirname "$0")/.."
MAXARRAY=${MAXARRAY:-1000}; MAXPAR=${MAXPAR:-0}

dir=rates_results/slurm; mkdir -p "$dir"
list=$(mktemp "$dir/runs_$(date +%m%d-%H%M)_XXXX")   # one list per submission: tasks read their line in it
python3 run_scripts/run_list.py > "$list" || exit 1

for h in $(cut -d ' ' -f 1 "$list" | sort -nu); do   # wall-time limits (hours)
  grep "^$h " "$list" | split -l "$MAXARRAY" -d -a 2 - "${list}_${h}h_"
  for part in "${list}_${h}h_"*; do
    array="1-$(wc -l < "$part")"; (( MAXPAR > 0 )) && array+="%$MAXPAR"
    cmd=(sbatch --array="$array" --time="$h:00:00" --output="$dir/%x_%A_%a.out" $SBATCH_ARGS
         run_scripts/rates_task.sbatch "$part")
    echo "${cmd[*]}"
    if [[ "${SUBMIT:-1}" == 1 ]]; then "${cmd[@]}"; fi
  done
done
