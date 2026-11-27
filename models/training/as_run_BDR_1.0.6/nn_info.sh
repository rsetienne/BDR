#!/bin/bash
# Information analysis: ONE array task trains ONE network on ONE variant (a subset of the 69 summary numbers) and writes the loss of every held-out check network.
# Do not run by hand; submit_info.sh submits it:  sbatch --array=1-26%40 nn_info.sh species families
# A finished variant is skipped, so resubmitting the whole array only redoes the missing ones.
#SBATCH --job-name=nn_info
#SBATCH --time=04:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --output=logs/nn_info_%x_%A_%a.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_py
dd=$1; set=$2; t=${SLURM_ARRAY_TASK_ID:?this script is an array task}
line=$(sed -n "$((t + 1))p" $INFO/variants_$set.tsv); [ -n "$line" ] || { echo "no variant number $t in $INFO/variants_$set.tsv"; exit 1; }
name=$(echo "$line" | cut -f1); seed=$(echo "$line" | cut -f3); cols=$(echo "$line" | cut -f4)
if [ "$set" = families ]; then n=$INFO_N_FAMILIES; mm=$((${T_INFO_MIN_FAMILIES:-210})); else n=$INFO_N_SINGLE; mm=$((${T_INFO_MIN_SINGLE:-90})); fi
out=$INFO/${dd}_$set/$name
if grep -q '"finished": true' $out/member0/history.json 2>/dev/null; then echo "variant $name of $dd/$set is already finished: nothing to do"; exit 0; fi
echo "variant $name ($set, $dd) on $(hostname), $(date): $n training networks, $(echo $cols | tr ',' '\n' | wc -l) input numbers, seed $seed"
$PYTHON -c "import torch, numpy; print('torch', torch.__version__, 'numpy', numpy.__version__)"
$PYTHON train_mdn.py --data $RUN/data_$dd --ntrain $n --out $out --first 0 --nmembers 1 --epochs $EPOCHS_INFO --patience $PATIENCE \
        --threads ${SLURM_CPUS_PER_TASK:-2} --max-minutes $mm --seed $seed --cols "$cols" --no-export
echo "finished $(date)"
