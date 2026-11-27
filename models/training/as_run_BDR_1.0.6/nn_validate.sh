#!/bin/bash
# Steps 5-6: build the model file with R and run the checks of the design on the held-out check networks:  sbatch nn_validate.sh species
# Result: BDR_NN_<dd>_<mode>.rds (the model file for the package), $RUN/val_<dd>_val.rds (all results), $RUN/val_<dd>.log
#SBATCH --job-name=nn_val
#SBATCH --time=03:00:00
#SBATCH --mem=12G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_val_%x_%j.out
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
dd=$1
nm=$(grep -l '"finished": true' $RUN/models_$dd/member*/history.json 2>/dev/null | wc -l || true); echo "finished members: $nm (expected $N_MEMBERS)"
[ "$nm" -eq "$N_MEMBERS" ] || { echo "ERROR: not all members have finished; rerun the missing training tasks (see the README)"; exit 1; }
nt=$(grep -l '"stopped_by": "time limit"' $RUN/models_$dd/member*/history.json 2>/dev/null | wc -l || true); [ "$nt" -eq 0 ] || echo "WARNING: $nt member(s) stopped at the time limit before the learning rate reached zero; they are less well trained (see history.json); say so in your report"
Rscript check_r_vs_torch.R $RUN/models_$dd 2>&1 | tee $RUN/check_r_vs_torch_$dd.log
Rscript validate_prod.R $RUN/data_$dd $dd $RUN/models_$dd $RUN/val_$dd $NDRAWS 2>&1 | tee $RUN/val_$dd.log
cp $RUN/val_${dd}_model.rds BDR_NN_${dd}_$MODE.rds
echo "model file: BDR_NN_${dd}_$MODE.rds"; echo "finished $(date)"
