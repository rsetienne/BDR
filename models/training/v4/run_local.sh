#!/bin/bash
# Runs the whole chain, one step after the other, WITHOUT Slurm on one computer.  Only for a test of the scripts with the tiny trial sizes
# (the production run is far too big for one computer).  It runs the same scripts that the Slurm jobs run.
#   NO_MODULES=1 BDR_LIB=/path/to/R/library PYTHON=/path/to/python bash run_local.sh      (BDR 1.0.18 or later and Rcpp etc. in BDR_LIB; PyTorch in that python)
set -e
cd "$(dirname "$0")"; export MODE=trial NO_MODULES=${NO_MODULES:-1}; source ./config.sh
export SLURM_SUBMIT_DIR=$PWD; mkdir -p logs $RUN/pools
for dd in species population; do
  for t in $(seq 0 $N_TASKS); do SLURM_ARRAY_TASK_ID=$t bash nn_sim.sh $dd; done
  bash nn_merge.sh $dd
  for k in $(seq 0 $((N_MEMBERS - 1))); do SLURM_ARRAY_TASK_ID=$k bash nn_train.sh $dd; done
  bash nn_validate.sh $dd
done
bash nn_report.sh
echo "ALL DONE $(date)"
