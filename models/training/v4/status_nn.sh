#!/bin/bash
# What is done so far:  bash status_nn.sh [trial|production]
cd "$(dirname "$0")"; export MODE=${1:-production}; source ./config.sh
for dd in species population; do
  np=$(ls $RUN/pools/pool_${dd}_*.rds 2>/dev/null | wc -l || true); nm=$(ls -d $RUN/models_$dd/member* 2>/dev/null | wc -l || true)
  nd=$(grep -l '"finished": true' $RUN/models_$dd/member*/history.json 2>/dev/null | wc -l || true); npz=$(grep -l '"paused": true' $RUN/models_$dd/member*/history.json 2>/dev/null | wc -l || true)
  echo "$dd: pools $np of $((N_TASKS + 1)); merged data: $([ -f $RUN/data_$dd/dims.txt ] && cat $RUN/data_$dd/dims.txt || echo no); members started $nm, finished $nd of $N_MEMBERS, paused $npz; validation: $([ -f $RUN/val_${dd}_val.rds ] && echo done || echo no)"
  [ "$npz" -gt 0 ] && echo "   $npz member(s) of $dd PAUSED at the time limit of their job: when no nntrain job of $dd is running any more, cancel the waiting jobs (bash cancel_nn.sh) and run bash submit_nn.sh $MODE again (README section 6)"
done
echo "results tarball: $([ -f $RESULTS_NAME.tar.gz ] && echo "$RESULTS_NAME.tar.gz is there" || echo "not made yet (the job nnreport makes it at the very end)")"
echo "report: $([ -f $RUN/report/production_tables.md ] && echo done || echo no);  figures: $(ls $RUN/report/*.png 2>/dev/null | wc -l) png files"
echo "(\"no\" means: not finished yet.  It is normal while the jobs before it are waiting or running.  The jobs below tell which.)"
echo "--- jobs in the queue (name, state, time used, reason or node):"
if command -v squeue > /dev/null 2>&1; then squeue --me -h -o "%i %j %T %M %R" 2>/dev/null | sort -k2,2 -k1,1 | head -60; else echo "(squeue not found here)"; fi
echo "--- last line of the newest training logs (progress of the members):"
for dd in species population; do
  for f in $(ls -t logs/nn_train_nntrain_${dd}_*.out 2>/dev/null | head -$N_MEMBERS); do echo "$dd: $(basename $f): $(grep -E 'pass [0-9]+:|stopped by' $f | tail -n 1 | cut -c1-150)"; done
done
