#!/bin/bash
# Step 4: train one member of the ensemble per array task:  sbatch --array=0-4 nn_train.sh species     (trial: --array=0-0)
# The training stops itself after TRAIN_MAX_MIN minutes (config.sh) and keeps its best weights, so a slow node does not lose the work.
#SBATCH --job-name=nn_train
# The #SBATCH values below are the production values; submit_nn.sh overrides them from config.sh. They matter when you submit a member by hand:
# then it gets the full time (23:50:00) as well.
#SBATCH --time=23:50:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/nn_train_%x_%A_%a.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_py
dd=$1; k=${SLURM_ARRAY_TASK_ID:?this script is an array task}
if grep -q '"finished": true' $RUN/models_$dd/member$k/history.json 2>/dev/null; then echo "member $k of $dd is already finished: nothing to do"; exit 0; fi
echo "member $k of $dd on $(hostname), $(date)"; $PYTHON -c "import torch, numpy; print('torch', torch.__version__, 'numpy', numpy.__version__)"
NTRAIN=$(awk '{print $4}' $RUN/data_$dd/dims.txt)
$PYTHON train_mdn.py --data $RUN/data_$dd --ntrain $NTRAIN --out $RUN/models_$dd --first $k --nmembers 1 \
        --epochs $EPOCHS --patience $PATIENCE --threads ${SLURM_CPUS_PER_TASK:-4} --max-minutes $TRAIN_MAX_MIN
echo "finished $(date)"
