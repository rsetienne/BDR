#!/usr/bin/env bash
# One Slurm task prepares graphs for one BDR diversity-dependence type.
set -euo pipefail
CONFIG="${PILOT_CONFIG:?submit_pilot.sh must export PILOT_CONFIG}"
source "$CONFIG"
DD="${1:?pass species or population}"
case "$DD" in species|population) ;; *) echo "dd_type must be species or population" >&2; exit 2 ;; esac
OUT="${DATA_ROOT}/${DD}"

if [[ -f "${OUT}/DONE.txt" ]]; then
  echo "Pilot data already complete for ${DD}; skipping."
  exit 0
fi
if [[ -d "$OUT" ]] && [[ -n "$(find "$OUT" -mindepth 1 -maxdepth 1 -print -quit)" ]]; then
  echo "Partial pilot data exist at ${OUT}; inspect before rerunning." >&2
  exit 2
fi

if [[ "$NO_MODULES" != 1 ]]; then
  module purge || true
  module load "$R_MODULE"
fi
export R_LIBS_USER="$BDR_LIB"
echo "BDR library: ${R_LIBS_USER}"
Rscript "${HERE}/extract_graph_pilot.R" "$DD" "$V4_DIR" "$OUT" "$N_TRAIN" "$N_TEST" "$(pilot_seed_base "$DD")"
test -f "${OUT}/DONE.txt"
