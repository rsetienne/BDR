#!/usr/bin/env bash
# Score the tabular baseline and graph-conditioned NSF on the shared fresh test set.
set -euo pipefail
CONFIG="${PILOT_CONFIG:?submit_evaluation.sh must export PILOT_CONFIG}"
source "$CONFIG"
DD="${1:?pass species or population}"
case "$DD" in species|population) ;; *) echo "dd_type must be species or population" >&2; exit 2 ;; esac
DATA="${DATA_ROOT}/${DD}"
TABULAR="${MODEL_ROOT}/tabular_${DD}"
HYBRID="${MODEL_ROOT}/hybrid_${DD}"
if [[ ! -f "${DATA}/DONE.txt" || ! -f "${TABULAR}/member0/manifest.txt" || ! -f "${HYBRID}/model.pt" ]]; then
  echo "Pilot data or trained model is missing for ${DD}." >&2
  exit 2
fi
if [[ "$NO_MODULES" != 1 ]]; then
  module purge || true
  module load "$PY_MODULE"
fi
"$PYTHON" "${HERE}/evaluate_pilot.py" --data "$DATA" --tabular "$TABULAR" --hybrid "$HYBRID" \
  --out "${RESULT_ROOT}/comparison_${DD}.json" --draws "$N_DRAWS" \
  --threads "${SLURM_CPUS_PER_TASK:-$TRAIN_CPUS}"
