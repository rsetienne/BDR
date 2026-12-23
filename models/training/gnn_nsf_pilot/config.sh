#!/usr/bin/env bash
# Paths and conservative pilot sizes. This folder belongs under models/training/.

set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BDR_ROOT="$(cd "${HERE}/../../.." && pwd)"
V4_DIR="${BDR_ROOT}/models/training/v4"
POOL_DIR="${V4_DIR}/run/pools"
RUN_DIR="${PILOT_RUN_DIR:-${HERE}/run}"
DATA_ROOT="${RUN_DIR}/data"
MODEL_ROOT="${RUN_DIR}/models"
LOG_ROOT="${RUN_DIR}/logs"
RESULT_ROOT="${RUN_DIR}/results"

# Keep the pilot modest: 100k existing v4 training rows and 10k freshly
# simulated test networks per dd_type. The pool rows are replayed from seeds.
N_TRAIN="${N_TRAIN:-100000}"
N_TEST="${N_TEST:-10000}"
N_EPOCHS="${N_EPOCHS:-40}"
PATIENCE="${PATIENCE:-10}"
MAX_VAL="${MAX_VAL:-10000}"
N_DRAWS="${N_DRAWS:-200}"
TRAIN_MAX_MIN="${TRAIN_MAX_MIN:-1380}"
PREP_TIME="${PREP_TIME:-06:00:00}"
TRAIN_TIME="${TRAIN_TIME:-23:50:00}"
PREP_CPUS="${PREP_CPUS:-4}"
TRAIN_CPUS="${TRAIN_CPUS:-4}"
PREP_MEMORY="${PREP_MEMORY:-12G}"
TRAIN_MEMORY="${TRAIN_MEMORY:-32G}"
PY_MODULE="${PY_MODULE:-PyTorch/2.7.1-foss-2024a-CUDA-12.6.0}"
R_MODULE="${R_MODULE:-R/4.5.1-gfbf-2025a}"
PYTHON="${PYTHON:-python}"
NO_MODULES="${NO_MODULES:-0}"

# These held-out seeds are above the previously documented v4/check ranges.
pilot_seed_base() {
  case "$1" in
    species) echo 2120000000 ;;
    population) echo 2130000000 ;;
    *) echo "unknown dd_type: $1" >&2; return 2 ;;
  esac
}

# Reuse the library selection rules and module names from the merged v4 run.
# Its config predates nounset-safe sourcing, so briefly disable set -u here.
if [[ -f "${V4_DIR}/config.sh" ]]; then
  MODE=production
  set +u
  source "${V4_DIR}/config.sh"
  set -u
fi

mkdir -p "${DATA_ROOT}" "${MODEL_ROOT}" "${LOG_ROOT}" "${RESULT_ROOT}"
