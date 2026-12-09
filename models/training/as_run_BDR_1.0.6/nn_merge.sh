#!/bin/bash
# Step 3: merge the pool files into the binary training files (memory-light).  submit_nn.sh submits it after the simulation tasks have finished:  sbatch nn_merge.sh species
#SBATCH --job-name=nn_merge
#SBATCH --time=02:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_merge_%x_%j.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
dd=$1
Rscript merge_stream.R $dd $RUN/pools $RUN/data_$dd $N_TASKS
echo "finished $(date)"
