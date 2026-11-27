#!/bin/bash
# Step 7: tables and figures of both models from the validation results:  sbatch nn_report.sh     (after both nn_validate.sh jobs)
# report_prod.R writes the markdown tables and three summary figures; plot_results.R writes the full set of figures (one PDF) from the results of the run.
# The same plot_results.R can be run on your own computer on the collected results (see the README).  The last line collects everything into one tarball.
#SBATCH --job-name=nn_report
#SBATCH --time=00:30:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_report_%j.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
Rscript report_prod.R $RUN/report $RUN/val_species_val.rds $RUN/val_population_val.rds $RUN
Rscript plot_results.R $RUN $RUN/report/figures || echo "plot_results.R failed (the tables are fine); run it again by hand and send me the message"
bash collect_results.sh $MODE
echo "finished $(date)"
