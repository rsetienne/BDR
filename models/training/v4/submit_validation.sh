#!/bin/bash
# Submits ONLY the validation of both models and the report (not simulation, merge or training).  Use it
#   (a) when training has finished (check with bash status_nn.sh) but the validation or the report did not run or failed, or
#   (b) when the training of a model is still queued or running and you want to REPLACE the validation job that is already waiting for it:
#       sbatch keeps its own copy of a script from the moment of submission, so a job that is already in the queue does NOT see a correction of nn_validate.sh.
# Case (b): first cancel the waiting jobs named nnval_species, nnval_population and nnreport (NOT the nntrain jobs):  squeue --me ; scancel <jobid> ...
# Then:   bash submit_validation.sh trial      or      bash submit_validation.sh production
# A validation job waits for the training job of its model if that is still in the queue (found by its name nntrain_<model>); the report waits for both validations.
set -e
cd "$(dirname "$0")"
export MODE=${1:-trial}; source ./config.sh
mkdir -p logs
ex="--export=ALL,MODE=$MODE,R_MODULE=$R_MODULE,PY_MODULE=$PY_MODULE,BDR_LIB=$BDR_LIB,PUBLISHED=$PUBLISHED"
jv=""
for dd in species population; do
  tj=""; if command -v squeue > /dev/null 2>&1; then tj=$(squeue --me -h --name=nntrain_$dd -o %F 2>/dev/null | sort -u | head -n 1); fi
  dep=""; [ -n "$tj" ] && dep="--dependency=afterok:$tj"
  jx=$(sbatch --parsable $dep --time=$T_VAL $ex --job-name=nnval_$dd nn_validate.sh $dd)
  echo "$dd: validation $jx   $([ -n "$tj" ] && echo "(waits for the training job $tj)" || echo "(no training job of this model is in the queue: starts as soon as it can)")"; jv="$jv:$jx"
done
jr=$(sbatch --parsable --dependency=afterok$jv $ex --job-name=nnreport nn_report.sh)
echo "report $jr   (starts when both validations have finished without error)"
echo "follow with:  squeue --me      and      bash status_nn.sh $MODE"
