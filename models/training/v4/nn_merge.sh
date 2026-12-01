#!/bin/bash
# Step 2: merge the pool files into the binary training files (memory-light).  submit_nn.sh submits it after the simulation tasks have finished:  sbatch nn_merge.sh species
# A merge that has finished (its dims.txt exists) is not done again, so submitting the chain again after a failure later on does not redo it.
#SBATCH --job-name=nn_merge
#SBATCH --time=03:00:00
#SBATCH --mem=12G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_merge_%x_%j.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
dd=$1
if [ -s $RUN/data_$dd/dims.txt ]; then echo "$RUN/data_$dd is complete ($(cat $RUN/data_$dd/dims.txt)): nothing to do"; exit 0; fi
Rscript merge_stream.R $dd $RUN/pools $RUN/data_$dd $N_TASKS
echo "finished $(date)"
