#!/usr/bin/env bash
# Site-specific paths for Habrok. Edit this file before submitting jobs.

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TRAIN_SCRIPT="${HERE}/train_nsf.py"
MODE="${MODE:-production}"                 # production or trial, matching models/training/v4/config.sh
case "${MODE}" in
  production|trial) ;;
  *) echo "MODE must be production or trial" >&2; return 1 2>/dev/null || exit 1 ;;
esac
case "${MODE}" in
  production) DEFAULT_RUN="${HERE}/../v4/run" ;;
  trial)      DEFAULT_RUN="${HERE}/../v4/trial" ;;
esac
RUN="${NSF_RUN:-${DEFAULT_RUN}}"

# The v4 data directories contain X.bin, Z.bin, and dims.txt (40M production
# rows, or the small trial data). Keep NSF outputs separate from the MDN runs.
OUT_ROOT="${NSF_OUT_ROOT:-${RUN}/models_nsf}"
N_MEMBERS="${N_MEMBERS:-5}"
if [[ "${MODE}" == trial ]]; then
  N_MEMBERS="${N_MEMBERS_TRIAL:-1}"
  EPOCHS="${EPOCHS:-3}"
  TRAIN_MAX_MIN="${TRAIN_MAX_MIN:-20}"
else
  EPOCHS="${EPOCHS:-60}"
  TRAIN_MAX_MIN="${TRAIN_MAX_MIN:-1380}"
fi
PATIENCE="${PATIENCE:-100000}"
PY_MODULE="${PY_MODULE:-PyTorch/2.7.1-foss-2024a-CUDA-12.6.0}"
R_MODULE="${R_MODULE:-R/4.5.1-gfbf-2025a}"
PYTHON="${PYTHON:-python}"
BDR_LIB="${BDR_LIB:-${HOME}/R/BDR_lib_R451}"
NO_MODULES="${NO_MODULES:-0}"

