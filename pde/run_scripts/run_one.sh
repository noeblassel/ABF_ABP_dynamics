#!/usr/bin/env bash
# run_one.sh (Noe Blassel, December 2026)

# Usage:  run_scripts/run_one.sh HOURS LOG FreeFEM-arguments...
cd "$(dirname "$0")/.."

log=$2; shift 2
mkdir -p "$(dirname "$log")"
echo "start $log"
if ! FreeFem++ -nw "$@" > "$log" 2>&1; then
  echo "FAILED $log:" >&2
  tail -n 5 "$log" >&2
  exit 1
fi
grep -qF "(converged)" "$log" || echo "WARNING: psi_inf_h did not converge (see $log)" >&2
echo "done  $log in $SECONDS s"
