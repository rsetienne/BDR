#!/usr/bin/env bash
# Submit separate Python and R evaluations after all training jobs finish.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PILOT_CONFIG="${HERE}/config.sh"
source "$PILOT_CONFIG"
PARTITION_ARGS=()
if [[ -n "${PARTITION:-}" ]]; then PARTITION_ARGS=(--partition="$PARTITION"); fi

for dd in species population; do
  if [[ ! -f "${DATA_ROOT}/${dd}/DONE.txt" || ! -f "${MODEL_ROOT}/tabular_${dd}/member0/history.json" || ! -f "${MODEL_ROOT}/hybrid_${dd}/history.json" ]]; then
    echo "Missing data or model output for ${dd}; finish training before evaluation." >&2
    exit 2
  fi
  if ! grep -Eq '"finished"[[:space:]]*:[[:space:]]*true' "${MODEL_ROOT}/tabular_${dd}/member0/history.json" || \
     ! grep -Eq '"finished"[[:space:]]*:[[:space:]]*true' "${MODEL_ROOT}/hybrid_${dd}/history.json"; then
    echo "A training run is not marked finished for ${dd}." >&2
    exit 2
  fi
  if [[ ! -f "${BDR_ROOT}/models/BDR_NN_NSF_${dd}_v2.rds" ]]; then
    echo "Missing production model: ${BDR_ROOT}/models/BDR_NN_NSF_${dd}_v2.rds" >&2
    exit 2
  fi
done

for dd in species population; do
  job="$(sbatch --parsable --job-name="gnn_eval_${dd}" --cpus-per-task=4 --mem=16G --time=23:50:00 \
    --export="ALL,PILOT_CONFIG=${PILOT_CONFIG}" --output="${LOG_ROOT}/%x-%j.out" \
    "${PARTITION_ARGS[@]}" "${HERE}/evaluate_pilot.sh" "$dd")"
  echo "tabular and hybrid evaluation (${dd}): ${job}"
  job="$(sbatch --parsable --job-name="gnn_prod_${dd}" --cpus-per-task=2 --mem=8G --time=23:50:00 \
    --export="ALL,PILOT_CONFIG=${PILOT_CONFIG}" --output="${LOG_ROOT}/%x-%j.out" \
    "${PARTITION_ARGS[@]}" "${HERE}/score_production_nsf.sh" "$dd")"
  echo "production NSF evaluation (${dd}): ${job}"
done
echo "Evaluation outputs will be written under ${RESULT_ROOT}."
