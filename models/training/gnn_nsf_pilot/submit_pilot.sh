#!/usr/bin/env bash
# Prepare fresh graph data, then submit matched tabular-NSF and hybrid jobs.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PILOT_CONFIG="${HERE}/config.sh"
source "$PILOT_CONFIG"

if command -v squeue >/dev/null 2>&1; then
  while IFS= read -r job; do
    case "$job" in
      gnnprep_*|gnnpilot_*)
        echo "A GNN-NSF pilot job is already queued/running: ${job}" >&2
        echo "Check with: squeue --me" >&2
        exit 1
        ;;
    esac
  done < <(squeue --me -h -o '%j')
fi

PARTITION="${PARTITION:-}"
PARTITION_ARGS=()
if [[ -n "$PARTITION" ]]; then PARTITION_ARGS=(--partition="$PARTITION"); fi

for dd in species population; do
  prep_job=""
  if [[ ! -f "${DATA_ROOT}/${dd}/DONE.txt" ]]; then
    prep_job="$(sbatch --parsable --job-name="gnnprep_${dd}" --cpus-per-task="$PREP_CPUS" --mem="$PREP_MEMORY" \
      --time="$PREP_TIME" --export="ALL,PILOT_CONFIG=${PILOT_CONFIG}" --output="${LOG_ROOT}/%x-%j.out" \
      "${PARTITION_ARGS[@]}" "${HERE}/prepare_data.sh" "$dd")"
    echo "${dd}: graph preparation ${prep_job}"
  else
    echo "${dd}: verified pilot graph data already exists"
  fi
  dependency=()
  if [[ -n "$prep_job" ]]; then dependency=(--dependency="afterok:${prep_job}"); fi
  for kind in tabular hybrid; do
    job_id="$(sbatch --parsable "${dependency[@]}" --job-name="gnnpilot_${dd}_${kind}" \
      --cpus-per-task="$TRAIN_CPUS" --mem="$TRAIN_MEMORY" --time="$TRAIN_TIME" \
      --export="ALL,PILOT_CONFIG=${PILOT_CONFIG}" --output="${LOG_ROOT}/%x-%j.out" \
      "${PARTITION_ARGS[@]}" "${HERE}/train_model.sh" "$dd" "$kind")"
    echo "${kind}_${dd}: training job ${job_id}"
  done
done

echo "Follow with: squeue --me"
echo "Logs: ${LOG_ROOT}"
