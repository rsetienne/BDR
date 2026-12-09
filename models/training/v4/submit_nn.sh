#!/bin/bash
# Submits the whole BDR_NN chain of VERSION 4 (missing species, 40 million networks per model) for both models, with job dependencies:
#   simulation (array) -> merge -> training (array of members) -> validation -> report (which also collects all results into one tarball)
#   bash submit_nn.sh trial          tiny sizes, folder trial/ (run this first and look at the result)
#   bash submit_nn.sh production     the real run, folder run/
# Run it from this folder, which must be on /scratch.  Set R_MODULE, PY_MODULE and BDR_LIB first if they differ from the defaults of config.sh;
# they are passed on to the jobs.   A step starts only if the step before it has finished WITHOUT error (afterok); see the README for what to do if one task fails.
# Submitting again after a failure (or after a member paused at the time limit of its job) is safe: finished pool files, a finished merge and finished members are
# skipped, and a paused member continues after its last finished pass.
set -e
cd "$(dirname "$0")"
export MODE=${1:-trial}; source ./config.sh
# Refuse a second submission while jobs of a first one are still in the queue: two chains would write into the same folder and disturb each other.
if command -v squeue > /dev/null 2>&1 && [ -z "$FORCE" ]; then
  nq=$(squeue --me -h -o %j 2>/dev/null | grep -cE '^(nnsim|nnmerge|nntrain|nnval|nnreport)' || true)
  if [ "$nq" -gt 0 ]; then
    echo "STOP: $nq job(s) of a BDR_NN run are still in the queue (look with: squeue --me)."
    echo "Submitting again would start a second chain that writes into the same folder. Wait until they have finished, or cancel them first: bash cancel_nn.sh"
    echo "Only if you are sure:  FORCE=1 bash submit_nn.sh $MODE"; exit 1
  fi
fi
# A new run (its folder does not exist yet) starts with an empty logs/ folder, so the results tarball of the production run does not contain the logs of the trial.
# The old logs are moved aside (never deleted).  Re-submitting a run that already has a folder keeps its logs.
if [ ! -d $RUN ] && [ -d logs ] && [ -n "$(ls -A logs 2>/dev/null)" ]; then mv logs logs_before_$(date +%Y%m%d_%H%M%S); echo "the logs of earlier runs were moved to logs_before_*"; fi
mkdir -p logs $RUN
jv=""
for dd in species population; do
  ex="--export=ALL,MODE=$MODE,R_MODULE=$R_MODULE,PY_MODULE=$PY_MODULE,BDR_LIB=$BDR_LIB,PUBLISHED=$PUBLISHED"
  thr=""; [ "${SIM_THROTTLE:-0}" -gt 0 ] && thr="%$SIM_THROTTLE"
  js=$(sbatch --parsable --array=0-$N_TASKS$thr --time=$T_SIM --mem=$MEM_SIM $ex --job-name=nnsim_$dd nn_sim.sh $dd)
  jm=$(sbatch --parsable --dependency=afterok:$js --time=$T_MERGE --mem=$MEM_MERGE $ex --job-name=nnmerge_$dd nn_merge.sh $dd)
  jt=$(sbatch --parsable --dependency=afterok:$jm --array=0-$((N_MEMBERS - 1)) --time=$T_TRAIN --mem=$MEM_TRAIN --cpus-per-task=$CPUS_TRAIN $ex --job-name=nntrain_$dd nn_train.sh $dd)
  jx=$(sbatch --parsable --dependency=afterok:$jt --time=$T_VAL $ex --job-name=nnval_$dd nn_validate.sh $dd)
  echo "$dd: simulation $js -> merge $jm -> training $jt -> validation $jx"
  jv="$jv:$jx"
done
jr=$(sbatch --parsable --dependency=afterok$jv --export=ALL,MODE=$MODE,R_MODULE=$R_MODULE,BDR_LIB=$BDR_LIB,PUBLISHED=$PUBLISHED --job-name=nnreport nn_report.sh)
echo "report $jr"
echo "follow with:  squeue --me      and      bash status_nn.sh $MODE"
