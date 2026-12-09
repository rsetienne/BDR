#!/bin/bash
# Step 2: simulate networks.  One array task = one pool file.  Tasks 0..N_TASKS-1: training networks; task N_TASKS: the held-out check networks.
# Do not run by hand; submit_nn.sh submits it:  sbatch --array=0-100 nn_sim.sh species   (production), --array=0-2 (trial).  A finished task is skipped, so
# resubmitting the whole array only redoes the missing tasks.
#SBATCH --job-name=nn_sim
#SBATCH --time=03:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_sim_%x_%A_%a.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
dd=$1; t=${SLURM_ARRAY_TASK_ID:?this script is an array task}
if [ "$t" -ge "$N_TASKS" ]; then n=$N_CHECK; else n=$N_PER_TASK; fi
mkdir -p $RUN/pools; out=$RUN/pools/pool_${dd}_$(printf %03d "$t").rds
if [ -s "$out" ]; then echo "$out exists: nothing to do"; exit 0; fi
seed0=$(( $(seed_base $dd) + t * SEEDS_PER_TASK ))
echo "task $t of $dd on $(hostname): $n networks, seeds from $seed0, started $(date)"
Rscript sim_task.R $dd $n $seed0 "$out.tmp"
mv "$out.tmp" "$out"
echo "finished $(date)"
