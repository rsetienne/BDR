#!/bin/bash
# Steps 4-5: build the model file and run the checks of the design on the held-out check networks:  sbatch nn_validate.sh species
# Version 4: also scores the published version 3 model on the same networks (PUBLISHED in config.sh: the folder models/ of the repository), if it is there.
# Result: BDR_NN_<dd>_<mode>.rds (the model file for the package), $RUN/val_<dd>_val.rds (all results), $RUN/val_<dd>.log
#SBATCH --job-name=nn_val
#SBATCH --time=06:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_val_%x_%j.out
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
dd=$1
nm=$(grep -l '"finished": true' $RUN/models_$dd/member*/history.json 2>/dev/null | wc -l || true); echo "finished members: $nm (expected $N_MEMBERS)"
if [ "$nm" -ne "$N_MEMBERS" ]; then
  np=$(grep -l '"paused": true' $RUN/models_$dd/member*/history.json 2>/dev/null | wc -l || true)
  echo "ERROR: not all members have finished ($np paused at the time limit of their job). Cancel the jobs that still wait (bash cancel_nn.sh) and run"
  echo "       bash submit_nn.sh $MODE   again: finished steps are skipped and a paused member continues after its last finished pass (README section 6)."; exit 1
fi
nt=$(grep -l '"stopped_by": "time limit"' $RUN/models_$dd/member*/history.json 2>/dev/null | wc -l || true); [ "$nt" -eq 0 ] || echo "WARNING: $nt member(s) stopped at the time limit before the learning rate reached zero; they are less well trained (see history.json); say so in your report"
Rscript check_r_vs_torch.R $RUN/models_$dd 2>&1 | tee $RUN/check_r_vs_torch_$dd.log
V3=$PUBLISHED/BDR_NN_${dd}_v3.rds; [ -f "$V3" ] || { echo "NOTE: $V3 not found: no comparison with the published version 3 model (set PUBLISHED in config.sh)"; V3=""; }
Rscript validate_prod.R $RUN/data_$dd $dd $RUN/models_$dd $RUN/val_$dd $NDRAWS "$V3" 2>&1 | tee $RUN/val_$dd.log
cp $RUN/val_${dd}_model.rds BDR_NN_${dd}_$MODE.rds
echo "model file: BDR_NN_${dd}_$MODE.rds"; echo "finished $(date)"
