#!/bin/bash
# What is done so far:  bash status_nn.sh [trial|production]
cd "$(dirname "$0")"; export MODE=${1:-production}; source ./config.sh
for dd in species population; do
  np=$(ls $RUN/pools/pool_${dd}_*.rds 2>/dev/null | wc -l || true); nm=$(ls -d $RUN/models_$dd/member* 2>/dev/null | wc -l || true)
  nd=$(grep -l '"finished": true' $RUN/models_$dd/member*/history.json 2>/dev/null | wc -l || true)
  echo "$dd: pools $np of $((N_TASKS + 1)); merged data: $([ -f $RUN/data_$dd/dims.txt ] && cat $RUN/data_$dd/dims.txt || echo no); members started $nm, finished $nd of $N_MEMBERS; validation: $([ -f $RUN/val_${dd}_val.rds ] && echo done || echo no)"
done
echo "results tarball: $([ -f $RESULTS_NAME.tar.gz ] && echo "$RESULTS_NAME.tar.gz is there" || echo "not made yet (the final job nnfinish makes it after everything has ended)")"
echo "report: $([ -f $RUN/report/production_tables.md ] && echo done || echo no);  figures: $([ -f $RUN/report/figures/results_figures.pdf ] && echo done || echo no)"
for dd in species population; do
  for s in families single; do
    nv=$(grep -c . $INFO/variants_$s.tsv 2>/dev/null || true); nf=$(grep -l '"finished": true' $INFO/${dd}_$s/*/member0/history.json 2>/dev/null | wc -l || true)
    [ -n "$nv" ] && [ "$nv" -gt 0 ] && echo "information analysis, $dd, $s: $nf of $nv variants finished"
  done
done
[ -f $INFO/info_species.rds ] && echo "information analysis collected: $INFO/info_species.rds and info_population.rds"
echo "(\"no\" means: not finished yet.  It is normal while the jobs before it are waiting or running.  The jobs below tell which.)"
echo "--- jobs in the queue (name, state, time used, reason or node):"
if command -v squeue > /dev/null 2>&1; then squeue --me -h -o "%i %j %T %M %R" 2>/dev/null | sort -k2,2 -k1,1 | head -60; else echo "(squeue not found here)"; fi
echo "--- last line of the newest training logs (progress of the members):"
for dd in species population; do
  for f in $(ls -t logs/nn_train_nntrain_${dd}_*.out 2>/dev/null | head -$N_MEMBERS); do echo "$dd: $(basename $f): $(grep -E 'pass [0-9]+:|stopped by' $f | tail -n 1 | cut -c1-150)"; done
done
