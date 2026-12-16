#!/usr/bin/env bash
# run_rates.sh (Noe Blassel, December 2026)

# Usage:  run_scripts/run_rates.sh                    (E5 points of run_scripts/potential_points.txt)
#         POINTS=run_scripts/regime_points.txt EXPS="LARGE_RHO LARGE_R" RES=rates_results/regimes run_scripts/run_rates.sh
#         python3 run_scripts/run_list.py             (print the run list only)

cd "$(dirname "$0")/.."
set -o pipefail
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

python3 run_scripts/run_list.py | xargs -r -L 1 -P "${NJOBS:-12}" run_scripts/run_one.sh
