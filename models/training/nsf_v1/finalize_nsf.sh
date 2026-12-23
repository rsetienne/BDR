#!/usr/bin/env bash
# Build both package RDS files, run the held-out R density check, and print
# publication metadata (MD5 and size). Run after every array member completes.

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"
REPO_ROOT="$(cd "${HERE}/../../.." && pwd)"
if [[ "${NO_MODULES}" != 1 ]]; then
  module purge
  module load "${R_MODULE}"
fi
if [[ -n "${BDR_LIB:-}" ]]; then export R_LIBS_USER="${BDR_LIB}"; fi
mkdir -p "${REPO_ROOT}/models"

for dd in species population; do
  data_dir="${RUN}/data_${dd}"
  train_dir="${OUT_ROOT}/NSF_${dd}_v1"
  # Since BDR 1.0.31 build_nsf_model.R takes the first 500,000 training rows as the reference for the
  # warnings about the input; the registered v1 files have the earlier reference (20,000 held-out rows).
  # A rebuild therefore gives the v2 file (the same networks; only the reference differs), so it is saved as v2.
  model_file="${REPO_ROOT}/models/BDR_NN_NSF_${dd}_v2.rds"
  gm_model_file="${REPO_ROOT}/models/BDR_NN_GM_${dd}_v4.rds"
  Rscript "${HERE}/build_nsf_model.R" "${dd}" "${data_dir}" "${train_dir}" "${model_file}"
  Rscript "${HERE}/validate_nsf.R" "${model_file}" "${data_dir}" 5000 "${gm_model_file}"
  Rscript "${HERE}/validate_nsf_parity.R" "${model_file}" "${train_dir}"
done

echo "Review held-out loss and R/PyTorch parity. Assess posterior calibration separately before publishing, then add the exact MD5 and byte sizes to the package registry."

