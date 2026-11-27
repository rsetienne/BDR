# BDR_NN with a lognormal prior, version 3: a complete new run (10 million networks per model, 200 passes, no early stopping)

Everything in this folder runs on Habrok (Slurm). It does the same two things as version 2:

1. **Retrains the two networks** (species-dependent and population-dependent diversity dependence) on 10 million simulated networks each, with **lognormal priors**, as an ensemble of 5 members per model.
2. **Measures the information in each of the 69 summary numbers** (the "information analysis") and draws figures of all the results.

Terms used throughout: the *completion rate* is the first rate of the process (lambda_0 in the species model, lambda in the population model) and the *subdivision rate* is the second (lambda_s in the species model, lambda_s0 in the population model). Both are per crown age. A *pass* (also called an epoch) shows every training network to the neural network once.

The package BDR itself is unchanged: it is still **BDR 1.0.6** (the tarball is in this folder). Only the scripts that train and collect are new.

---

## 1. Why a new run, and what is different from version 2

**Why.** In version 2, four of the ten members (two per model) stopped by themselves long before the end. The rule was: stop when the validation loss has not reached a new best for 10 passes in a row. Reasoning step by step why this rule hurt:

1. The learning rate falls in a straight line from 0.001 to 0 over the planned number of passes. For most of the training it is still high.
2. While the learning rate is high, the validation loss goes up and down from pass to pass by amounts that are as large as the improvement per pass.
3. So ten passes without a new best can happen by chance, in the middle of the training, while the network is still improving.
4. Members that were stopped this way were 0.09 to 0.11 nats worse (species model) and 0.15 to 0.16 nats worse (population model) than the members that ran all passes. The members that ran on gained 0.10 to 0.12 nats after pass 56 alone.
5. The four stopped members also left the ensemble uneven, and the information analysis used the same rule, so its variants could be cut short in the same way.

You did not trust the result, so this is a complete new run rather than a repair of the four members.

| | version 2 | **version 3 (this folder)** |
|---|---|---|
| random seeds (which networks are simulated) | species 100,000,000, population 200,000,000 | species **800,000,000**, population **1,400,000,000**: different networks, so version 3 is an independent replicate of version 2 |
| passes per member | up to 100 | **200** (the learning rate now falls to 0 over 200 passes) |
| early stopping | after 10 passes without a new best | **off** (`PATIENCE=100000` in `config.sh`). Every member trains all passes. The weights of the pass with the lowest validation loss are kept, which is normally one of the last passes. |
| information analysis | variants were stopped by the same rule | variants **run all 60 passes** (more work: about 490 core-hours instead of about 230) |
| Slurm time of a training member | 12 hours | **23 hours 50 minutes** (`T_TRAIN`); the training also stops itself after 23 hours (`TRAIN_MAX_MIN`) and keeps its best weights |
| memory of a training member | 32 GB | 16 GB (version 2 needed at most 8.8 GB) |
| spike log | none | **`spikes.txt` per member**: every training batch with a loss above 30 is written down with the worst network in it, which input number was the most extreme, and its true parameters (to find out what causes the loss spikes seen in version 2; capped at 5,000 rows per member) |
| collecting the results | by hand, in pieces | **automatic**: a last job, `nnfinish`, draws all figures and writes ONE file, `nn_production_v3_results.tar.gz`, with models, validation, histories, spike logs, all job logs, a table of run times and memory per job, and `contents.txt` saying what is there and what is missing |
| logs of the trial | stayed in `logs/` and mixed with the production logs | moved aside to `logs_before_<date>` when the production run starts (moved, not deleted) |

Everything else (the lognormal prior and its table of bounds, the data window of 8 to 1,000 tips, the stop at 2,000 species, the 69 summary numbers, the network, 5 members per model, 1,024 networks per batch) is as in version 2; Appendix A below describes the prior and the data window, Appendix B the information analysis.

**Whether 200 passes beats 100 is an experiment.** Part of the late gain in version 2 came from the learning rate falling towards 0, not from the number of passes. Version 3 will show it by comparing with the 100-pass members of version 2 that ran to the end. Because the networks differ (new seeds), a difference of about 0.03 to 0.05 nats in the check-set loss between the two runs is what I expect from chance alone (my estimate, not a measurement). A practical scale: 0.05 nats over 7 parameters is about 0.7% narrower intervals.

---

## 2. Step 0: stop and delete the old Habrok run

I cannot do this for you (I have no access to Habrok); these are the commands to type yourself. The order matters.

**0.1 Look at what is running.**

```bash
squeue --me
```

**0.2 Cancel every job of the old run in ONE command.** All jobs of the BDR_NN scripts have names that start with `nn` (`nnsim_...`, `nnmerge_...`, `nntrain_...`, `nnval_...`, `nnreport`, `nninfo_...`). The command below cancels exactly those and nothing else:

```bash
squeue --me -h -o "%F %j" | awk '$2 ~ /^nn/ {print $1}' | sort -u | xargs -r scancel
sleep 10
squeue --me
```

Why in one command: the jobs wait for each other. If you cancel only some, the jobs behind them stay in the queue with the reason `DependencyNeverSatisfied`. If `squeue --me` still shows jobs whose names start with `nn`, run the first line again. When the queue shows no `nn...` jobs, the old run is stopped.

**0.3 Check that you have what you want from the old run.** On your Google Drive folder you have `nn_lognormal_results.tar.gz` (models, validation, histories, figures of the old run) and `BDR_NN_lognormal_v2.tar.gz` (its scripts). The old information analysis was still running when you packed the results, so whatever it had not finished will be lost. If you want anything else from the old folder, copy it now.

**0.4 Delete the old folder.** Deleting on /scratch is permanent: there is no trash can. Look first, then delete:

```bash
cd /scratch/$USER
ls                              # find the folder of the old run; I expect it is called BDR_NN_lognormal
du -sh BDR_NN_lognormal         # how much space it uses
rm -r BDR_NN_lognormal          # permanent
```

If the old folder has another name, use that name (type it out: no wildcards). If you also left the old tarballs on /scratch (`BDR_NN_lognormal_v2.tar.gz`, `nn_lognormal_results.tar.gz`), they can go too, since the copies on Drive stay.

**Do not delete** `$HOME/R/BDR_lib_R451` (and `$HOME/R/BDR_lib` if it exists). That is the installed BDR 1.0.6 with its R packages; version 3 finds and reuses it by itself.

---

## 3. Step by step: trial first, then production

### 3.1 Unpack version 3 into a NEW folder (never on top of the old one)

**Start every script with `bash`** (for example `bash submit_nn.sh trial`). Tarballs lose the execute permission, so `./submit_nn.sh` would say "Permission denied".

```bash
cd /scratch/$USER
tar xzf BDR_NN_lognormal_v3.tar.gz && cd BDR_NN_lognormal_v3
grep "^Version" $HOME/R/BDR_lib_R451/BDR/DESCRIPTION      # should print: Version: 1.0.6
```

If that prints `Version: 1.0.6`, BDR is already installed and `config.sh` will use it. If not (the file does not exist, or another version), install it once on an interactive node:

```bash
srun --time=01:00:00 --cpus-per-task=2 --mem=4GB --pty bash
bash install_BDR.sh
```

At its end `install_BDR.sh` prints what it expects (BDR 1.0.6, a simulated network with 34 tips, 69 features, the species cap, the prior of mu). **If the numbers differ, stop.** `bash check_environment.sh` (optional) checks the R and PyTorch modules step by step. If the module names have changed on Habrok, edit `R_MODULE` and `PY_MODULE` at the top of `config.sh` (`module spider R`, `module spider PyTorch`).

### 3.2 Trial (about 15 minutes)

```bash
bash submit_nn.sh trial            # tiny sizes: 4,000 training networks per model, 3 passes
bash submit_info.sh trial all      # the information analysis on tiny sizes (4 variants per list)
bash status_nn.sh trial            # what is done
```

`submit_info.sh` also submits the last job `nnfinish`, which waits for the report job and the information collection and then writes `nn_trial_v3_results.tar.gz`. When it exists:

```bash
tar xzf nn_trial_v3_results.tar.gz
cat nn_trial_v3_results/contents.txt
```

What `contents.txt` should say after the trial:

* for both models: model file yes, validation yes, members finished 1 of 1, ran all 3 passes 1, information analysis yes;
* report tables yes, figures 13 png files (figures 14 to 16 are not made in the trial);
* jobs that did not end COMPLETED: 0;
* logs without a Slurm report: 6 is normal in the trial. They are the six simulation logs (3 tasks per model): on Habrok the simulation logs never get a report, as the trial showed (the finishing job's own log also has none in the first tarball, because it cannot report before it has ended; running `bash collect_results.sh trial` once more adds it). Whether the simulation tasks completed is in `sacct.txt` of the same tarball, which lists the state and run time of every job;
* members that stopped at the time limit: 0.

Also look at `nn_trial_v3_results/check_r_vs_torch_species.log` (the difference of the log density between R and PyTorch should be about 1e-6 or smaller) and at `nn_trial_v3_results/slurm_summary.tsv` (one line per job: state, node, run time, memory). The poor accuracy after 3 passes on 4,000 networks is expected. In the trial the network with only the size can look better than the one with all 69 numbers; that means nothing.

Only when all of this works, go on.

### 3.3 Production

```bash
bash submit_nn.sh production           # simulation -> merge -> training (5 members per model) -> validation -> report
bash submit_info.sh production all     # the information analysis; it waits for the merge jobs by itself; also submits the last job nnfinish
bash status_nn.sh production           # look at it any time
```

Both submit scripts refuse to run while jobs of an earlier submission are still in the queue (override: `FORCE=1`). A task that has already finished is skipped, so after a failure you can submit the same step again (section 6).

### 3.4 What comes back

When everything has ended, the job `nnfinish` has written **`nn_production_v3_results.tar.gz`** in this folder (`bash status_nn.sh production` tells whether it is there). Put that one file in your Drive folder. Open `contents.txt` inside it first: it says what is there and what is missing. In production it should say that 1 log has no Slurm report: the finishing job's own log, which cannot report before it has ended. (In the trial the six simulation logs had no report; in the production run of version 3 they did.) `contents.txt` may also list one job as RUNNING although it has finished (the Slurm report block of one training log showed that state in the first collection); the `history_*.json` of that member says `finished: true` and `ran all 200 passes` is counted from it, so trust those. The run times of the simulation tasks are in `sacct.txt`; this file covers the last 10 days, so it also lists older jobs of yours, and only the jobs with numbers above the production submission belong to this run. The 10 million networks are not in it (they stay on /scratch; delete them when you no longer need them).

The figures are already drawn inside the tarball (`report/figures`). To redraw them on your own computer (R only, no packages needed): `tar xzf nn_production_v3_results.tar.gz` and then `Rscript plot_results.R nn_production_v3_results figures`.

---

## 4. What it costs (estimated from version 2 on Habrok; nodes differ)

| step | per model | both models |
|---|---|---|
| simulation (101 tasks of about 16 minutes each) | about 27 core-hours | about 54 core-hours |
| merge | 5 to 7 minutes, 9.2 GB | |
| training, 5 members, 4 cores each | 7 to 14 hours per member (200 passes at 125 to 247 seconds per pass); 6.5 to 8.8 GB | about 424 core-hours in all |
| validation | 3 minutes | |
| information analysis (families 3 million networks, single numbers 1 million, 60 passes each) | about 245 core-hours (my range 175 to 350) | about 490 core-hours |
| **total** | | **about 970 core-hours** |

**Measured in the production run of version 3 (from `slurm_summary.tsv` of the first collection, 8 November 2026).** Total **722 core-hours** instead of the 970 estimated above: simulation 51 (both models), training 309 (10 members of 7.0 to 9.0 hours on 4 cores; 6.3 to 7.3 GB of the 16 GB asked), information analysis 361 (families 126, single numbers 236; families 53 to 95 minutes and 0.8 to 3.1 GB, single numbers 17 to 43 minutes and 0.6 to 1.6 GB, both of the 16 GB asked), merge 7 minutes each (9.1 to 9.3 GB of 16 GB), validation 3 minutes (1.8 GB of 12 GB). Memory requests can be lowered next time: training 10 GB, merge 12 GB, information analysis 4 GB.

**Wall-clock time.** Simulation and merge need about an hour once the jobs start. The 10 training members then run side by side (40 cores in all) for 7 to 14 hours, and the information analysis runs alongside. So I expect about one day to a day and a half if the queue is not busy. A 23 hour 50 minute job goes to the longer partition, so it may wait longer in the queue than short jobs. The slowest node seen in version 2 would need 13.7 hours for 200 passes, so there is room of a factor 1.7 before the time limit.

The information analysis runs up to 40 array tasks at once per array (4 arrays, 2 cores each, so up to 320 cores). To be kinder to other users lower `INFO_CONCURRENCY` in `config.sh` before submitting.

**Disk.** About 7 GB per model (the merged training data about 3 GB, the pool files about 3.4 GB, the table of true parameters about 0.6 GB; extrapolated from the trial files), about 14 GB in all; check with `du -sh run` after the merge. The models themselves are about 1.2 MB per member.

---

## 5. What I will look at when the results arrive

1. `contents.txt`, `slurm_summary.tsv`: did all 10 members run all 200 passes (`stopped_by: epochs`), did any job fail, how long did each take.
2. Training curves and the `spikes.txt` files: how many loss spikes, and whether the worst networks have extreme values of `frac_h` or `frac_i` (events divided by tips, which are not log-transformed). That was my unverified explanation for the version 2 spikes.
3. Loss, coverage, interval widths, error against the number of tips: against version 2 (same prior, different networks), and 200 passes against 100.
4. The old version 2 models evaluated on the new, independent check networks: this separates "different networks" from "different training".
5. The information analysis with all variants run to the end. A variant that still stops at its own time limit (`stopped_by` and `passes` in `info_table_<model>_<set>.csv`; the limits are 210 minutes for the families and 90 minutes for the single numbers) is less well trained than the others, and its rise in loss is too large; Appendix B below explains how to read the information analysis.

No version of BDR contains a trained model yet (the model files are about 5 MB each, and `BDR_NN()` finds a default model only if the package has one in `extdata`). The models you can use today are the two files `BDR_NN_species_production.rds` and `BDR_NN_population_production.rds` in `nn_production_results.tar.gz` (the first production run, uniform-type prior, 3 million networks). Once you have seen the version 3 results, the models you choose can be put inside the package (BDR 1.0.7), so that `BDR_NN(net, dd_type)` works without a `model` argument.

---

## 6. If something goes wrong

* **Look first:** `bash status_nn.sh production` and `squeue --me`; the logs are in `logs/`.
* **A simulation task failed or timed out** (for example task 37 of the species model): `sbatch --array=37 --job-name=nnsim_species nn_sim.sh species`.
* **A training member failed** (for example member 2 of the population model; a node failure is the usual reason): `sbatch --array=2 --job-name=nntrain_population nn_train.sh population`. A finished member is skipped, so you can also give the whole range `--array=0-4`. Version 3 gives a hand-submitted member the full 23 hours 50 minutes and 16 GB by itself (in version 2 it got only 6 hours).
* **Validation or report missing after a repair:** `bash submit_validation.sh production`.
* **Information variants missing:** `FORCE=1 bash submit_info.sh production all` skips the finished variants; the collection job writes the missing ones to `run/info/info_missing_*.txt`, and the figures use whatever has finished.
* **After any repair, when everything has finished:** `sbatch nn_finish.sh` (or `bash collect_results.sh production`, which only copies) makes a new `nn_production_v3_results.tar.gz`. The earlier results folder is kept under the name `nn_production_v3_results.old_<date>`.
* **Jobs stuck in the queue with the reason `DependencyNeverSatisfied`:** an earlier step failed. Cancel them (step 0.2 in section 2 has the command) and repair the failed step as above.
* **Out of memory:** raise `MEM_MERGE`, `MEM_TRAIN` or `MEM_INFO` in `config.sh` and submit again.
* **Training stopped by the time limit** (`stopped_by: time limit` in `history.json`, counted in `contents.txt`): that member is less well trained. It should not happen; tell me.

---

## 7. What was tested, and what was not

**Tested here** (R 4.3.3, PyTorch 2.15, a few cores, no Slurm): the whole chain on the trial sizes through `run_local.sh` (simulation, merge, training, R against PyTorch, validation, information analysis, report and figures, the final collection into `nn_trial_v3_results.tar.gz` with `contents.txt`); the spike log, with a deliberately low threshold so that it wrote rows; the configuration values of the production mode (200 passes, no early stopping, 23:50:00, the new seeds); the summary table of Slurm reports on the real logs of version 2; `bash -n` on every shell script.

**Not tested:** the Slurm submission and the job dependencies of version 3 (no Slurm here; the trial on Habrok tests them), in particular the new job `nnfinish` and the moving aside of old logs; the 10-million scale and 200 passes (time and memory are extrapolated from version 2); whether 200 passes improves the networks; the cause of the loss spikes; real data.

---

## Appendix A. The prior and the data window (unchanged from version 2)

The bounds L and U per crown age are the **central 95% interval** of a **lognormal** prior, independent per parameter, from 0 to infinity: meanlog = ln(sqrt(U L)), sdlog = ln(U / L) / 3.92 (3.92 = 2 x 1.96). The network predicts **z = ln(parameter)**, with no clamp and no edges.

| parameter | L | U | meanlog | sdlog |
|---|---|---|---|---|
| completion rate | 0.1 | 100 | 1.151 | 1.762 |
| subdivision rate | 1 | 1,000 | 3.454 | 1.762 |
| mu (extinction) | 0.01 | 10 | -1.151 | 1.762 |
| mu_s | 0.01 | 100 | 0 | 2.350 |
| eta_tilde_h (hybridization, times K) | 0.001 | 10 | -2.303 | 2.350 |
| eta_tilde_i (introgression, times K) | 0.001 | 10 | -2.303 | 2.350 |
| K | 10 | 1,000 | 4.605 | 1.175 |

* **Data window.** Only networks with 8 to 1,000 tips are kept (by rejection: networks outside are thrown away).
* **Some draws are huge.** About 2.5% of the draws of K are above 1,000, and a few are above 5,000. A simulation with such a K could run for the whole 60-second limit and then be thrown away. So a simulation is **stopped as soon as more than 2,000 species are alive** (`MAX_SPECIES` in `prior_def.R`) and counted as "too many species". Of 85 draws stopped this way in 2 x 60,000 test draws (both models), every one would have ended above 1,000 tips if it had been run to the end, so none of them belonged in the window. The counts of the real run are in `data_summary.txt` of each model.
* **The posterior of a model is always relative to its own prior.** The model file records the lognormal prior, and `BDR_NN()` in BDR 1.0.6 reads it from there.
* **The losses of the lognormal models are not comparable with those of the first production run**, because z changed (ln parameter instead of a logit). Compare accuracy (error in log10), coverage and interval width instead.

---

## Appendix B. The information analysis: what it does and how to read it

For each model, one network is trained for every **variant**: a subset of the 69 summary numbers. Each network is then scored on the same 20,000 held-out check networks. A variant that is worse than the network with all 69 numbers lost information by dropping those numbers.

* **Families (3,000,000 networks per variant):** the 10 families (size, reticulation counts, branching times, lineages through time, terminal branches, internal branches, hybridization ages, introgression ages, parent branches of hybrids, descendants of hybrids): each left out in turn, each kept alone, three combined drops (timing = branching times + lineages through time; branch lengths = terminal + internal; all hybridization numbers), and **three baselines** with all 69 numbers and different seeds.
* **Single numbers (1,000,000 networks per variant):** each of the 69 numbers left out in turn; the size alone; the size plus one number (68 variants); three baselines.

How to read the numbers:

* The **rise** is the held-out loss of the variant minus that of the baseline (the mean of the three seeds), in nats. Positive: the information mattered.
* The **grey band** in figures 10, 14 and 15 is two standard deviations of the mean loss between the three baselines: the **chance variation of training**. A rise inside the band cannot be told from nothing. The black lines are 95% ranges of the difference over the check networks.
* **Redundancy:** two families that carry the same information both look unimportant when left out one at a time. That is why the combined drops, the "alone" bars (figure 11) and the single numbers added to the size (figure 15) are there. Figure 16 puts "informative alone" against "informative uniquely".
* **Limits:** one training per variant (apart from the baseline), the same architecture for all, and fewer networks than the production training; small differences are not reliable, large ones are.
* Look at the `stopped_by` and `passes` columns of `info_table_<model>_<set>.csv`: a variant that stopped at its time limit is less well trained than the others, and its rise is too large.
* A variant list can be cut short with `INFO_MAX_VARIANTS` in `config.sh` (used by the trial). The table of every variant is in `info_table_<model>_<set>.csv`.

The figures: 01 training curves, 02 coverage, 03 ranks, 04 truth against posterior median, 05 error by number of tips, 06 relative width by number of tips, 07 coverage by number of tips, 08 loss by group, 09 reticulation parameters by class, 10 families left out, 11 families alone, 12 family by parameter, 13 family by number of tips, 14 single numbers left out, 15 single numbers added to the size, 16 redundancy.
