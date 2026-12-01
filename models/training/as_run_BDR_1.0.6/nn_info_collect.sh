#!/bin/bash
# Collects the results of all variants into $INFO/info_species.rds and info_population.rds (submit_info.sh submits it after the variants, whatever their outcome).
#SBATCH --job-name=nninfo_collect
#SBATCH --time=00:30:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_info_collect_%j.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
Rscript info_collect.R $RUN $INFO
echo "finished $(date)"
