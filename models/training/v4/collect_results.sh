#!/bin/bash
# Puts everything that is worth keeping from a run into ONE file:  bash collect_results.sh [trial|production]   ->  nn_<mode>_v4_results.tar.gz
# (the two model files, the validation results, the training histories, the logs of ALL jobs and a table of their run times and memory use, the spike logs, the report,
#  and contents.txt that says what is there and what is missing; NOT the 40 million networks and NOT the checkpoints of the training).
# The nnreport job runs it by itself at the end; you can also run it by hand at any time (it only copies).
cd "$(dirname "$0")"; export MODE=${1:-production}; source ./config.sh
d=$RESULTS_NAME
[ -e $d ] && mv $d ${d}.old_$(date +%Y%m%d_%H%M%S)        # never mix with an earlier collection (the old folder is kept under another name)
mkdir -p $d/logs
for dd in species population; do
  cp BDR_NN_${dd}_$MODE.rds $d/ 2>/dev/null
  cp $RUN/val_${dd}_val.rds $RUN/val_$dd.log $RUN/check_r_vs_torch_$dd.log $d/ 2>/dev/null
  cp $RUN/data_$dd/data_summary.txt $d/data_summary_$dd.txt 2>/dev/null; cp $RUN/data_$dd/sim_summary.rds $d/sim_summary_$dd.rds 2>/dev/null; cp $RUN/data_$dd/meta_check.rds $d/meta_check_$dd.rds 2>/dev/null
  cp $RUN/data_$dd/prior.rds $d/prior_$dd.rds 2>/dev/null
  for f in $RUN/models_$dd/summary*.json; do cp $f $d/$(basename $f .json)_$dd.json 2>/dev/null; done
  for m in $RUN/models_$dd/member*; do b=$(basename $m)
    cp $m/history.json $d/history_${dd}_$b.json 2>/dev/null; cp $m/spikes.txt $d/spikes_${dd}_$b.txt 2>/dev/null; cp $m/check_nll.txt $d/check_nll_${dd}_$b.txt 2>/dev/null
    cp $m/pass_seconds.txt $d/pass_seconds_${dd}_$b.txt 2>/dev/null
  done
done
cp -r $RUN/report $d/ 2>/dev/null
cp logs/*.out $d/logs/ 2>/dev/null
# a table of the Slurm reports (Habrok appends them to the end of every log): state, partition, node, cores, reserved and used time, memory
{ printf "log\tstate\tpartition\tnode\tcores\treserved_time\tused_time\tmemory_reserved\tmemory_used\n"
  awk 'function val(l) { sub(/^[^:]*: */, "", l); sub(/ +$/, "", l); return l }
       function out() { printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", f, st, pa, no, co, rt, ut, mr, mu }
       FNR==1 { if (NR>1) out(); f=FILENAME; sub(/.*\//, "", f); st=pa=no=co=rt=ut=mr=mu="" }
       /^Partition /{pa=val($0)} /^Nodes /{no=val($0)} /^Cores /{co=val($0)} /^State /{st=val($0)} /^Reserved walltime/{rt=val($0)} /^Used walltime/{ut=val($0)} /^Total memory reserved/{mr=val($0)} /^Maximum memory used/{mu=val($0)}
       END { if (NR>0) out() }' logs/*.out 2>/dev/null | sort
} > $d/slurm_summary.tsv
command -v sacct > /dev/null 2>&1 && sacct -S $(date -d '10 days ago' +%F) --format=JobID,JobName%22,Partition,State,Elapsed,MaxRSS,ExitCode -X > $d/sacct.txt 2>/dev/null
# what is there and what is missing
{
  echo "collected $(date) from $(pwd), MODE=$MODE, run folder $RUN"
  for dd in species population; do
    nh=$(ls $d/history_${dd}_member*.json 2>/dev/null | wc -l); nf=$(grep -l '"finished": true' $d/history_${dd}_member*.json 2>/dev/null | wc -l); np=$(grep -l '"stopped_by": "epochs"' $d/history_${dd}_member*.json 2>/dev/null | wc -l)
    echo "$dd: model file $([ -f $d/BDR_NN_${dd}_$MODE.rds ] && echo yes || echo MISSING); validation $([ -f $d/val_${dd}_val.rds ] && echo yes || echo MISSING); members with a history $nh of $N_MEMBERS, finished $nf, ran all $EPOCHS passes $np"
  done
  echo "report tables: $([ -f $d/report/production_tables.md ] && echo yes || echo MISSING); figures: $(ls $d/report/*.png 2>/dev/null | wc -l) png files; logs: $(ls $d/logs/*.out 2>/dev/null | wc -l)"
  echo "jobs that did not end COMPLETED (from the Slurm reports): $(awk -F'\t' 'NR>1 && $2!="" && $2!="COMPLETED"' $d/slurm_summary.tsv | wc -l)"; awk -F'\t' 'NR>1 && $2!="" && $2!="COMPLETED" {print "   " $1 ": " $2}' $d/slurm_summary.tsv | head -20
  echo "logs without a Slurm report (job still running, or killed): $(awk -F'\t' 'NR>1 && $2==""' $d/slurm_summary.tsv | wc -l)"
  echo "members that stopped at the time limit: $(grep -l '"stopped_by": "time limit"' $d/history_*_member*.json 2>/dev/null | wc -l)   (should be 0)"
  echo "members paused at the time limit of a job and not yet continued: $(grep -l '"paused": true' $d/history_*_member*.json 2>/dev/null | wc -l)   (should be 0)"
  echo "comparison with the published version 3 models in the validation: $(for dd in species population; do Rscript -e "v <- tryCatch(readRDS('$d/val_${dd}_val.rds'), error = function(e) NULL); cat('$dd', if (is.null(v)) 'no validation' else if (is.null(v\$v3)) 'NO (version 3 model not found)' else 'yes', '; ')" 2>/dev/null; done)"
} | tee $d/contents.txt
tar czf $d.tar.gz $d && echo "written: $d.tar.gz ($(du -h $d.tar.gz | cut -f1))"
