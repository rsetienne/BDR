#!/bin/bash
# After a run: compares the two new models with the published models of the repository (BDR_NN_species_v3.rds and BDR_NN_population_v3.rds in the folder models/, two folders up)
# with compare_models.R (weights; loss on the check networks):   bash compare_with_published.sh [trial|production]      (default: production)
# Run it on an interactive node or as a short job; it needs about 2 GB and a few minutes for the 20,000 check networks of the production run.
# The result is written to $RUN/compare_<model>.log and shown on the screen.  Another folder for the published models:  PUBLISHED=/path/to/folder bash compare_with_published.sh
cd "$(dirname "$0")"; export MODE=${1:-production}; source ./config.sh; load_r
PUBLISHED=${PUBLISHED:-../..}
for dd in species population; do
  new=BDR_NN_${dd}_$MODE.rds; old=$PUBLISHED/BDR_NN_${dd}_v3.rds
  [ -f "$new" ] || { echo "$dd: $new is not there yet (nn_validate.sh makes it)"; continue; }
  [ -f "$old" ] || { echo "$dd: the published model $old is not there (set PUBLISHED=<folder that holds BDR_NN_${dd}_v3.rds>)"; continue; }
  echo "=============== $dd"; Rscript compare_models.R $dd $new $old $RUN/data_$dd 2>&1 | tee $RUN/compare_$dd.log
done
