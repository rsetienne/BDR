#!/bin/bash
# Last step: draws all figures again (now including the information analysis) and puts all results into ONE tarball (collect_results.sh).
# submit_info.sh submits it to start when the report job and the information collection job have both ended (whatever their outcome).
# If a step before it failed, it still runs and the tarball then says what is missing (contents.txt).
#SBATCH --job-name=nn_finish
#SBATCH --time=00:30:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_finish_%j.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
Rscript plot_results.R $RUN $RUN/report/figures || echo "plot_results.R failed (the tables are fine); run it again by hand and send me the message"
bash collect_results.sh $MODE
echo "finished $(date)"
