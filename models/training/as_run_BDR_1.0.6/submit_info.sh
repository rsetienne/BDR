#!/bin/bash
# Submits the information analysis: which of the 69 summary numbers carry how much information.  For every variant (a subset of the numbers) one network is trained
# on the first INFO_N_FAMILIES (families) or INFO_N_SINGLE (single numbers) training networks of the merged data, and scored on the 20,000 held-out check networks.
#   bash submit_info.sh trial|production [families|single|all]        (default: all)
# It can be started as soon as the merge jobs have finished (or are queued: the arrays then wait for them).  It does not need the main training.
# Cost (production, per model): families 26 trainings of about 1 hour on 2 cores, single numbers 141 trainings of about 20 minutes on 2 cores.
set -e
cd "$(dirname "$0")"
export MODE=${1:-trial}; WHAT=${2:-all}; source ./config.sh
if command -v squeue > /dev/null 2>&1 && [ -z "$FORCE" ]; then
  nq=$(squeue --me -h -o %j 2>/dev/null | grep -cE '^nninfo' || true)
  if [ "$nq" -gt 0 ]; then echo "STOP: $nq job(s) of the information analysis are still in the queue (squeue --me). Wait, or cancel them first. Only if you are sure:  FORCE=1 bash submit_info.sh $MODE $WHAT"; exit 1; fi
fi
mkdir -p logs $INFO; load_py
$PYTHON make_variants.py $INFO $INFO_MAX_VARIANTS
ex="--export=ALL,MODE=$MODE,R_MODULE=$R_MODULE,PY_MODULE=$PY_MODULE,BDR_LIB=$BDR_LIB"
sets=""; case "$WHAT" in families) sets="families";; single) sets="single";; all) sets="families single";; *) echo "second argument: families, single or all"; exit 1;; esac
jl=""
for dd in species population; do
  dep=""
  if [ ! -f $RUN/data_$dd/dims.txt ]; then
    tj=""; if command -v squeue > /dev/null 2>&1; then tj=$(squeue --me -h --name=nnmerge_$dd -o %F 2>/dev/null | sort -u | head -n 1); fi
    if [ -z "$tj" ]; then echo "ERROR: no merged data for $dd in $RUN/data_$dd and no merge job in the queue: run bash submit_nn.sh $MODE first"; exit 1; fi
    dep="--dependency=afterok:$tj"
  fi
  for s in $sets; do
    n=$(( $(wc -l < $INFO/variants_$s.tsv) - 1 ))
    if [ "$s" = families ]; then tl=$T_INFO_FAMILIES; else tl=$T_INFO_SINGLE; fi
    j=$(sbatch --parsable $dep --array=1-$n%$INFO_CONCURRENCY --time=$tl --mem=$MEM_INFO --cpus-per-task=$CPUS_INFO $ex --job-name=nninfo_${dd}_$s nn_info.sh $dd $s)
    echo "$dd $s: $n variants, array job $j"; jl="$jl:$j"
  done
done
jc=$(sbatch --parsable --dependency=afterany$jl $ex --job-name=nninfo_collect nn_info_collect.sh)
echo "collection job $jc (starts when all variants have finished, whatever their outcome; it lists the variants that are missing)"
echo $jc > $INFO/jobid_collect.txt
if [ -s $RUN/jobid_report.txt ]; then
  jr=$(cat $RUN/jobid_report.txt)
  jf=$(sbatch --parsable --dependency=afterany:$jr:$jc $ex --job-name=nnfinish nn_finish.sh)
  echo "final job $jf (starts when the report job $jr and the collection job $jc have ended: draws all figures and writes the ONE results tarball $RESULTS_NAME.tar.gz)"
else
  echo "NOTE: no report job is known ($RUN/jobid_report.txt is missing): the final job was not submitted. When everything has finished, run:  bash collect_results.sh $MODE"
fi
echo "follow with:  squeue --me      and      bash status_nn.sh $MODE"
