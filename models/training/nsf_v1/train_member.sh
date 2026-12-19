#!/usr/bin/env bash
# One Slurm array task trains one ensemble member.
# Usage: sbatch ... train_member.sh species|population

set -euo pipefail
CONFIG_FILE="${NSF_CONFIG:-${SLURM_SUBMIT_DIR:-$PWD}/models/training/nsf_v1/config.sh}"
if [[ ! -r "${CONFIG_FILE}" ]]; then
  echo "Cannot read NSF config: ${CONFIG_FILE}" >&2
  exit 1
fi
source "${CONFIG_FILE}"

DD_TYPE="${1:?pass species or population}"
case "${DD_TYPE}" in species|population) ;; *) echo "dd_type must be species or population" >&2; exit 2 ;; esac
MEMBER="${SLURM_ARRAY_TASK_ID:?run this script as a Slurm array job}"
DATA_DIR="${RUN}/data_${DD_TYPE}"
OUT_DIR="${OUT_ROOT}/NSF_${DD_TYPE}_v1"
mkdir -p "${OUT_DIR}"

if [[ "${NO_MODULES}" != 1 ]]; then
  module purge
  module load "${PY_MODULE}"
fi
NTRAIN="$(awk '{print $4}' "${DATA_DIR}/dims.txt")"

echo "Host: $(hostname)"
echo "Model: NSF_${DD_TYPE}; member ${MEMBER} of ${N_MEMBERS}"
echo "Data: ${DATA_DIR} (${NTRAIN} training rows)"
echo "Output: ${OUT_DIR}/member${MEMBER}"
test -r "${DATA_DIR}/X.bin" && test -r "${DATA_DIR}/Z.bin" && test -r "${DATA_DIR}/dims.txt"
"${PYTHON}" -c "import torch, numpy; print('torch', torch.__version__, 'numpy', numpy.__version__)"
if grep -q '"finished": true' "${OUT_DIR}/member${MEMBER}/history.json" 2>/dev/null; then
  echo "Member ${MEMBER} is already complete; skipping."
  exit 0
fi
if [[ -f "${OUT_DIR}/member${MEMBER}/checkpoint.pt" ]]; then echo "Resuming from the saved checkpoint."; fi

"${PYTHON}" "${TRAIN_SCRIPT}" \
  --data "${DATA_DIR}" \
  --ntrain "${NTRAIN}" \
  --out "${OUT_DIR}" \
  --first "${MEMBER}" \
  --nmembers 1 \
  --threads "${SLURM_CPUS_PER_TASK:-4}" \
  --epochs "${EPOCHS}" \
  --patience "${PATIENCE}" \
  --device cpu \
  --resume \
  --max-minutes "${TRAIN_MAX_MIN}"

