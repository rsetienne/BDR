#!/usr/bin/env bash
# Submit one Slurm array per model. The output folder is resumable.

set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

# Slurm stages the submitted script in a spool directory, so pass the config path explicitly.
NSF_CONFIG="${HERE}/config.sh"
export NSF_CONFIG

mkdir -p "${OUT_ROOT}/logs"
CPUS="${CPUS:-4}"
MEMORY="${MEMORY:-32G}"
WALLTIME="${WALLTIME:-23:50:00}"
if [[ "${MODE}" == trial ]]; then MEMORY="${MEMORY_TRIAL:-8G}"; WALLTIME="${WALLTIME_TRIAL:-00:30:00}"; fi
PARTITION="${PARTITION:-}"
PARTITION_ARGS=()
NSF_CONT_CPUS="${CPUS}"
NSF_CONT_MEMORY="${MEMORY}"
NSF_CONT_WALLTIME="${WALLTIME}"
NSF_CONT_PARTITION="${PARTITION}"
export NSF_CONT_CPUS NSF_CONT_MEMORY NSF_CONT_WALLTIME NSF_CONT_PARTITION
if [[ -n "${PARTITION}" ]]; then PARTITION_ARGS=(--partition="${PARTITION}"); fi

for dd in species population; do
  job_id=$(sbatch --parsable \
    --job-name="nsf-${dd}" \
    --array="0-$((N_MEMBERS - 1))" \
    --cpus-per-task="${CPUS}" \
    --mem="${MEMORY}" \
    --time="${WALLTIME}" \
    --export="ALL,NSF_CONFIG=${NSF_CONFIG}" \
    "${PARTITION_ARGS[@]}" \
    --output="${OUT_ROOT}/logs/%x-%A_%a.out" \
    "${HERE}/train_member.sh" "${dd}")
  echo "Submitted NSF_${dd} array: ${job_id}"
done

