#!/bin/bash
# Step 6: tables and figures of both models from the validation results:  sbatch nn_report.sh     (after both nn_validate.sh jobs)
# report_prod.R (version 4) writes the markdown tables (also per class of sampling fraction, and against the published version 3 models) and three figures.
# The last line collects everything into one tarball.
#SBATCH --job-name=nn_report
#SBATCH --time=00:30:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_report_%j.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
Rscript report_prod.R $RUN/report $RUN/val_species_val.rds $RUN/val_population_val.rds $RUN
bash collect_results.sh $MODE
echo "finished $(date)"
