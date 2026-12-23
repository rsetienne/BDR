#!/usr/bin/env bash
# Train one matched-budget model. Exit code 3 pauses and queues a continuation.
set -euo pipefail
CONFIG="${PILOT_CONFIG:?submit_pilot.sh must export PILOT_CONFIG}"
source "$CONFIG"
DD="${1:?pass species or population}"
KIND="${2:?pass tabular or hybrid}"
case "$DD" in species|population) ;; *) echo "dd_type must be species or population" >&2; exit 2 ;; esac
case "$KIND" in tabular|hybrid) ;; *) echo "model kind must be tabular or hybrid" >&2; exit 2 ;; esac
DATA="${DATA_ROOT}/${DD}"
if [[ ! -f "${DATA}/DONE.txt" ]]; then echo "Pilot data are incomplete: ${DATA}" >&2; exit 2; fi
OUT="${MODEL_ROOT}/${KIND}_${DD}"
mkdir -p "$OUT"

if [[ "$NO_MODULES" != 1 ]]; then
  module purge || true
  module load "$PY_MODULE"
fi
"$PYTHON" -c "import torch,numpy; print('torch',torch.__version__,'numpy',numpy.__version__)"

if [[ "$KIND" == tabular ]]; then
  HISTORY="${OUT}/member0/history.json"
  if [[ -f "$HISTORY" ]] && "$PYTHON" -c 'import json,sys; sys.exit(0 if json.load(open(sys.argv[1])).get("finished") else 1)' "$HISTORY"; then
    echo "Tabular baseline already finished for ${DD}; skipping."
    exit 0
  fi
  TRAINER="${HERE}/../nsf_v1/train_nsf.py"
  if "$PYTHON" "$TRAINER" --data "$DATA" --ntrain "$N_TRAIN" --out "$OUT" --first 0 --nmembers 1 \
      --threads "${SLURM_CPUS_PER_TASK:-$TRAIN_CPUS}" --epochs "$N_EPOCHS" --patience "$PATIENCE" \
      --max-val "$MAX_VAL" --bs 128 --device cpu --resume --max-minutes "$TRAIN_MAX_MIN"; then
    exit 0
  else
    status=$?
  fi
else
  HISTORY="${OUT}/history.json"
  if [[ -f "$HISTORY" ]] && "$PYTHON" -c 'import json,sys; sys.exit(0 if json.load(open(sys.argv[1])).get("finished") else 1)' "$HISTORY"; then
    echo "Hybrid pilot already finished for ${DD}; skipping."
    exit 0
  fi
  if "$PYTHON" "${HERE}/train_hybrid_nsf.py" --data "$DATA" --out "$OUT" --ntrain "$N_TRAIN" \
      --threads "${SLURM_CPUS_PER_TASK:-$TRAIN_CPUS}" --epochs "$N_EPOCHS" --patience "$PATIENCE" \
      --max-val "$MAX_VAL" --batch-size 128 --resume --max-minutes "$TRAIN_MAX_MIN"; then
    exit 0
  else
    status=$?
  fi
fi

if [[ "$status" -eq 3 ]]; then
  next="$(sbatch --parsable --dependency="afterany:${SLURM_JOB_ID:?missing SLURM_JOB_ID}" \
    --job-name="gnnpilot_${DD}_${KIND}" --cpus-per-task="$TRAIN_CPUS" --mem="$TRAIN_MEMORY" --time="$TRAIN_TIME" \
    --export="ALL,PILOT_CONFIG=${CONFIG}" --output="${LOG_ROOT}/%x-%j.out" \
    "${HERE}/train_model.sh" "$DD" "$KIND")"
  echo "${KIND}_${DD} paused; continuation queued as ${next}."
  exit 0
fi
echo "${KIND}_${DD} training exited with status ${status}." >&2
exit "$status"
