#!/usr/bin/env bash
# Run one held-out posterior calibration job; automatically resubmit if it
# reaches its safe pause point. The R script checkpoints every few blocks.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${NSF_CONFIG:-${HERE}/config.sh}"

if [[ -z "${NSF_CALIB_DD:-}" ]]; then
  case "${SLURM_ARRAY_TASK_ID:-}" in
    0) dd="species" ;;
    1) dd="population" ;;
    *) echo "Set NSF_CALIB_DD or submit this as array tasks 0 and 1." >&2; exit 2 ;;
  esac
else
  dd="${NSF_CALIB_DD}"
fi
if [[ "${dd}" != species && "${dd}" != population ]]; then
  echo "NSF_CALIB_DD must be species or population." >&2
  exit 2
fi

REPO_ROOT="$(cd "${HERE}/../../.." && pwd)"
NSF_MODEL="${REPO_ROOT}/models/BDR_NN_NSF_${dd}_v2.rds"     # v1 (same networks) was removed in BDR 1.0.32
GM_MODEL="${REPO_ROOT}/models/BDR_NN_GM_${dd}_v4.rds"
DATA_DIR="${RUN}/data_${dd}"
OUT_DIR="${OUT_ROOT}/calibration"
OUT_PREFIX="${OUT_DIR}/NSF_${dd}_v2"
mkdir -p "${OUT_DIR}/logs"
for path in "${NSF_MODEL}" "${GM_MODEL}" "${DATA_DIR}/dims.txt"; do
  if [[ ! -e "${path}" ]]; then echo "Required input is missing: ${path}" >&2; exit 1; fi
done

module purge
module load "${R_MODULE}"
if [[ -n "${BDR_LIB}" ]]; then export R_LIBS_USER="${BDR_LIB}"; fi
export BDR_CALIB_PAUSE_SECONDS="${CALIB_PAUSE_SECONDS:-79200}"

set +e
Rscript "${HERE}/validate_nsf_calibration.R" \
  "${NSF_MODEL}" "${GM_MODEL}" "${DATA_DIR}" "${OUT_PREFIX}" \
  "${CALIB_DRAWS:-1000}" "${CALIB_BLOCK:-500}" "${CALIB_N:-all}" \
  "${CALIB_CHECKPOINT_EVERY:-10}"
rc=$?
set -e

if [[ "${rc}" -eq 75 ]]; then
  walltime="${CALIB_WALLTIME:-23:50:00}"
  memory="${CALIB_MEMORY:-16G}"
  cpus="${CALIB_CPUS:-1}"
  partition="${CALIB_PARTITION:-${PARTITION:-}}"
  partition_args=()
  if [[ -n "${partition}" ]]; then partition_args=(--partition="${partition}"); fi
  next_job=$(sbatch --parsable \
    --job-name="nsf-cal-${dd}" \
    --cpus-per-task="${cpus}" --mem="${memory}" --time="${walltime}" \
    --export="ALL,NSF_CONFIG=${NSF_CONFIG:-${HERE}/config.sh},NSF_CALIB_DD=${dd}" \
    "${partition_args[@]}" \
    --output="${OUT_DIR}/logs/%x-%j.out" \
    --error="${OUT_DIR}/logs/%x-%j.err" \
    "${HERE}/run_nsf_calibration.sh")
  echo "Calibration paused safely; submitted continuation ${next_job} for ${dd}."
  exit 0
fi
exit "${rc}"
