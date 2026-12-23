#!/usr/bin/env bash
# Submit one calibration job for species and one for population.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
if [[ "${MODE}" != production ]]; then
  echo "NSF posterior calibration uses MODE=production and the production v4 holdout." >&2
  exit 1
fi

NSF_CONFIG="${HERE}/config.sh"
export NSF_CONFIG
CALIB_WALLTIME="${CALIB_WALLTIME:-23:50:00}"
CALIB_MEMORY="${CALIB_MEMORY:-16G}"
CALIB_CPUS="${CALIB_CPUS:-1}"
CALIB_PARTITION="${CALIB_PARTITION:-${PARTITION:-}}"
LOG_DIR="${OUT_ROOT}/calibration/logs"
mkdir -p "${LOG_DIR}"
PARTITION_ARGS=()
if [[ -n "${CALIB_PARTITION}" ]]; then PARTITION_ARGS=(--partition="${CALIB_PARTITION}"); fi

job_id=$(sbatch --parsable \
  --job-name="nsf-calibration" \
  --array="0-1" \
  --cpus-per-task="${CALIB_CPUS}" \
  --mem="${CALIB_MEMORY}" \
  --time="${CALIB_WALLTIME}" \
  --export="ALL,NSF_CONFIG=${NSF_CONFIG}" \
  "${PARTITION_ARGS[@]}" \
  --output="${LOG_DIR}/%x-%A_%a.out" \
  --error="${LOG_DIR}/%x-%A_%a.err" \
  "${HERE}/run_nsf_calibration.sh")
echo "Submitted NSF posterior calibration array (species and population): ${job_id}"
echo "Results and logs will be under ${OUT_ROOT}/calibration/"
