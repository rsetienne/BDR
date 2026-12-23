#!/usr/bin/env bash
# Score the package's current NSF v2 on the same held-out pilot networks.
set -euo pipefail
CONFIG="${PILOT_CONFIG:?submit_evaluation.sh must export PILOT_CONFIG}"
source "$CONFIG"
DD="${1:?pass species or population}"
case "$DD" in species|population) ;; *) echo "dd_type must be species or population" >&2; exit 2 ;; esac
DATA="${DATA_ROOT}/${DD}"
MODEL="${BDR_ROOT}/models/BDR_NN_NSF_${DD}_v2.rds"
if [[ ! -f "${DATA}/DONE.txt" || ! -f "$MODEL" ]]; then
  echo "Pilot data or production NSF v2 model is missing for ${DD}." >&2
  exit 2
fi
if [[ "$NO_MODULES" != 1 ]]; then
  module purge || true
  module load "$R_MODULE"
fi
export R_LIBS_USER="$BDR_LIB"
Rscript "${HERE}/score_production_nsf.R" "$MODEL" "$DATA" "${RESULT_ROOT}/production_nsf_${DD}.csv" "$N_DRAWS"
