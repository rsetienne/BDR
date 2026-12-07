# BDR_NN version 4 on Habrok: models for networks with missing species

Written 2026-11-29 for BDR 1.0.18; since 2026-12-07 the scripts need BDR 1.0.19 (section 2). These scripts make two new model files (species and population) that `BDR_NN(..., missnumspec = )` can use for networks in which some extant species are missing. They are the scripts of version 3 (`../current/`) with the changes listed in section 9.

## 1. Summary in plain words

* **Why.** The published models (version 3) were trained on complete networks. On networks with missing species they estimate K as if the species in the network were all the species, so K comes out too low by about the sampling fraction (the share of the extant species that is in the network). A pilot showed that a model that is also told the number of missing species is calibrated at every sampling fraction and is as good as before on complete networks (project notes `BDR_NN_missing_species_pilot_README.md`).
* **What the run does.** For each model: simulate 40 million training networks and 100,000 held-out check networks. Every extant species of a network is in it with a probability f, the sampling fraction of that network: f = 1 for a quarter of the draws, otherwise f is uniform between 0.2 and 1. Then: write the networks into binary files with 70 inputs (the 69 summary numbers and log(all extant species / species in the network)), train 5 members for 60 passes, build the model file, and check it on the check networks, per class of sampling fraction, next to the published version 3 model on the same networks.
* **Why 40 million.** You asked for 4 times the 10 million of version 3, so that the complete networks alone are about as many as in all of version 3: about 29% of the accepted networks are simulated with f = 1, and about 33% have no missing species (in the pilot).
* **What it costs** (my estimate from version 3 and the pilot): about 620 core-hours. Simulation about 280 (version 3: 51; 4 times as many networks, and with missing species about 1.4 times as long per network), training about 340 (10 members of 7.5 to 10 hours on 4 cores), merge and validation a few. Wall-clock time: about half a day (simulation about 1 to 2 hours with 200 tasks at a time, merge half an hour, training 7.5 to 10 hours, validation half an hour), plus the waiting in the queue. Disk on `/scratch`: about 65 GB (the pool files about 14 GB per model, the training files about 17.5 GB per model). Check that you have that much space.
* **What you do.** Apply the patch, install the package, run the small trial, then the real run, and send me one file at the end (sections 2 to 7).
* **What comes back.** `nn_production_v4_results.tar.gz`: the two model files, the validation, the report with tables and figures, the training histories and all logs. Not the 40 million networks.

## 2. Once: the package

The run needs **BDR 1.0.19** (the simulator with missing species, models with 70 inputs, `BDR_NN(..., missnumspec)`, and, since 1.0.19, summary numbers that take seconds instead of days for the rare networks with hundreds of thousands of hybridizations; with 1.0.18, species task 364 of the production run could not finish). Apply the patch of 1.0.18 to your checkout (or pull it from GitHub once it is pushed), then on Habrok, in a checkout of the repository on `/scratch`:

```
cd /scratch/$USER/BDR_repo            # your checkout, with 1.0.18 in it
git pull                              # if 1.0.18 is on GitHub
cd models/training/v4
srun --time=01:00:00 --cpus-per-task=2 --mem=4GB --pty bash      # an interactive node: R packages are compiled
bash install_BDR.sh                # builds and installs BDR from the repository (three folders up); ends with the test check_BDR.R
bash check_environment.sh          # the modules (R, PyTorch); every line should say OK
exit
```

* `install_BDR.sh` ends with `OK: the package fits these scripts.` If it says `WRONG`, do not submit anything; the line above it says what is wrong (for example `BDR is older than 1.0.19`). The test simulates two networks whose numbers must be exactly the expected ones: the network of version 3 (34 tips) and the same history with half of the species sampled (19 of 34).
* The library folder is the one of version 3 (`$HOME/R/BDR_lib_R451`); installing 1.0.18 there replaces 1.0.17 or older. The scripts of version 3 (`../current/`) also work with 1.0.18.
* Start every script with `bash`. The module names are at the top of `config.sh` (`R/4.5.1-gfbf-2025a`, `PyTorch/2.7.1-foss-2024a-CUDA-12.6.0`), as in version 3.

## 3. A small run first (a few minutes)

```
bash submit_nn.sh trial
bash status_nn.sh trial
```

The trial simulates 4,000 training and 1,000 check networks per model, trains 1 member for 3 passes, validates and makes the report. When `status_nn.sh trial` says `validation: done` for both models and `report: done`, look at:

* `trial/check_r_vs_torch_species.log`: the difference between R and PyTorch must be below 1e-5 (here 7.6e-07).
* `trial/val_species.log`: a table per class of sampling fraction, and at the end the same for the published model `BDR_NN_species_v3.rds`. If it says `no version 3 model given`, the published models were not found in `models/` two folders up; set `PUBLISHED` in `config.sh` to the folder that holds them.
* `nn_trial_v4_results.tar.gz`: the collected results; `contents.txt` inside says what is there.

The numbers of the trial mean nothing (a model of 3 passes on 4,000 networks); only "it ran without error" counts. In my run of the trial, the trial model was much worse than version 3 on complete networks, as it should be at that size.

## 4. The real run

```
bash submit_nn.sh production
bash status_nn.sh production       # again and again; also: squeue --me
```

It submits for each model: 401 simulation tasks (tasks 0 to 399: 100,000 networks each; task 400: the 100,000 check networks; at most 200 of them at the same time, `SIM_THROTTLE` in `config.sh`), the merge, 5 training tasks of 4 cores and up to 23 hours 50 minutes, the validation, and at the end one report job that also collects everything into `nn_production_v4_results.tar.gz`. A step starts only if the step before it ended without error.

Expected times (my estimates; the parts were measured in version 3 and in my sandbox):

| step | jobs | time per job | memory per job (requested) |
|---|---|---|---|
| simulation | 401 per model | 5 to 60 minutes (version 3: 3 to 45 minutes; about 1.4 times as long with missing species) | under 1 GB (4 GB) |
| merge | 1 per model | about 30 minutes | under 2 GB (12 GB) |
| training | 5 per model | 7.5 to 10 hours (60 passes over 39.8 million networks) | about 15 GB, plus the file cache of the data (32 GB) |
| validation | 1 per model | about 30 minutes (100,000 check networks, version 4 and version 3) | a few GB (16 GB) |

If `sbatch` refuses an array of 401 tasks (a limit of the cluster), tell me; the array can be split.

## 5. While it runs

`bash status_nn.sh production` shows per model how many pool files exist, whether the merge is done, how many members have started, finished or paused, whether the validation is done, the jobs in the queue and the last line of each training log. "no" means "not finished yet".

## 6. If something fails, or a member pauses

* **A simulation task failed.** Wait until no job of the run is in the queue (or cancel the rest: `bash cancel_nn.sh`), then `bash submit_nn.sh production` again. Finished pool files are skipped; so are a finished merge and finished members.
* **A simulation task stopped with "task needs more than its 500000 seeds".** That means a very unusual task (it needs about 255,000). Send me its log; do not change the seeds yourself.
* **A member paused.** The training writes its state after every pass. If a member has not finished its 60 passes after 23 hours (a slow node), it stops by itself, writes `"paused": true` in its `history.json`, and the job ends with exit code 3; `status_nn.sh` then says `PAUSED`. Its validation cannot start, so the jobs after it wait forever. Do this: wait until no `nntrain` job of that model is running, then `bash cancel_nn.sh` (it cancels the waiting jobs of the run and nothing else), then `bash submit_nn.sh production`. The paused member continues after its last finished pass; the result is the same as without the break (tested, section 10). Finished members are skipped.
* **Slurm ended a training job** (time limit or node failure) before the member paused itself: the same as above; it continues after the last pass that was written.
* **Only the validation or the report failed:** `bash submit_validation.sh production`.

## 7. What to send me

When the last job (`nnreport`) has ended, `nn_production_v4_results.tar.gz` is in this folder. Put it in your Drive folder. `contents.txt` inside says what is there and what is missing.

I will then check the training histories, the calibration per class of sampling fraction, and the comparison with version 3 on complete networks, and if all is well add the two model files to the repository as `BDR_NN_species_v4.rds` and `BDR_NN_population_v4.rds` with their checksums, so that `BDR_nn_download_model()` can fetch them. The model files of the run itself are `BDR_NN_species_production.rds` and `BDR_NN_population_production.rds` in this folder; do not rename or recompress them.

## 8. What the validation reports

For each model, on the 100,000 check networks (never used for training):

* **per class of sampling fraction** (tips / extant species: 1, 0.8 to below 1, 0.6 to 0.8, 0.4 to 0.6, 0.2 to 0.4, below 0.2): the loss, the coverage of the 50, 80, 90 and 95% intervals of all seven parameters, the error and the mean absolute error of the posterior median, and the width of the 90% interval;
* the same for the **published version 3 model**, used as a user would use it who ignores the missing species (69 inputs, lower edge of K = tips - 1), and the **loss of version 4 minus version 3 per network**, overall and per class of sampling fraction, with its standard error. On complete networks this is the test of whether the new model is as good as the published one; in the pilot (at a much smaller size) the model with the extra input was as good as a model without it;
* as in version 3: by number of tips, by class of the network (hybridization), ranks of the true values, the warnings of `BDR_NN()`.

## 9. What differs from version 3 (`../current/`)

| | version 3 | version 4 |
|---|---|---|
| sampling | complete networks | every extant species in the network with probability f; f = 1 with probability 0.25, otherwise uniform between 0.2 and 1 (`P_COMPLETE`, `F_MIN` in `prior_def.R`); the window of 8 to 1,000 tips counts the species in the network; both crown lineages must keep a species in the network |
| inputs | 69 summary numbers | 69 summary numbers and log(all extant species / species in the network) |
| training networks per model | 10 million (100 tasks) | 40 million (400 tasks), at most 200 tasks at the same time |
| check networks per model | 20,000 | 100,000 |
| seeds | species 8e8 + t x 5e6, population 1.4e9 + t x 5e6 | species 1e8 + t x 500,000, population 4e8 + t x 500,000 (the range of version 2, whose models are no longer used; it does not touch version 3, the 2-million check or the pilot); a task stops with an error if it would need more than its 500,000 seeds |
| passes | 200 (1.91 million weight updates) | 60 (2.33 million weight updates: 1.2 times as many; each network is seen 60 times instead of 200) |
| training script | `train_mdn.py` | the faster loss of 14 November (the same function, 10 to 16% faster), no extra copy of the training data (half the memory; the same numbers), and `--resume` (state after every pass, pause and continue) |
| merge | meta data of the training networks kept in memory (`meta_train.rds`) | written to disk pool by pool (`meta_train.bin`, 16 columns, `meta_columns.txt`); a finished merge is not done again |
| time limits | simulation 3 h, merge 1 h, validation 1 h | simulation 6 h (one chunk of the pilot was 6 times slower than the others), merge 3 h, validation 6 h |
| validation and report | overall, by tips, by class | also by class of sampling fraction, and the version 3 model on the same networks |
| figures | `plot_results.R` (one PDF) | three PNG figures made by `report_prod.R` (coverage by sampling fraction, ranks, truth against median) |
| new helper | | `cancel_nn.sh` |

**Why 60 passes.** With 4 times as many networks, 200 passes would take 26 to 33 hours per member, more than one job allows. 60 passes give 1.2 times the weight updates of version 3, and every network is seen 60 times. Version 3 (200 passes) was better than version 2 (100 passes) by only 0.02 to 0.05 nats, and more distinct networks are worth at least as much as more passes over the same networks. With 60 passes a member needs 7.5 to 10 hours on the nodes of version 3, and about 15 hours on a node as slow as the slowest one of version 2, so it fits in one job; if not, it pauses and continues (section 6). `EPOCHS` in `config.sh` sets the number.

## 10. What I tested here, and what not (my sandbox: R 4.3.3, PyTorch 2.15.0 on 2 CPU cores, no Slurm)

Tested:

1. **The whole chain at the trial size**, twice: with `run_local.sh` (the steps one after the other) and with `submit_nn.sh trial` in which `sbatch` was replaced by a small stand-in script (this tests the order of the jobs and the arguments, not Slurm itself). Simulation, merge, training, model file, R against PyTorch (largest difference 7.6e-07), validation of version 4 and of the published version 3 models on the same networks, report, results tarball: all ran without error for both models.
2. **The training script gives the same weights as the faster script of 14 November** (bit for bit, 4 passes on 20,000 networks), and **a member that pauses and continues gives the same weights, history and check losses as one without a break** (bit for bit; paused after 2 of 4 passes). The same at the level of the job script `nn_train.sh` (paused by its time limit, continued by a second run).
3. **Memory of the training**: 2.47 GB with the new script against 3.12 GB with the old one at 2.5 million networks of 70 inputs (one pass, the same weights). Scaled to 40 million: about 15 GB.
4. **The simulation with missing species** is that of the pilot (BDR 1.0.17: 120 + 50 simulations identical to 1.0.16 at f = 1; the sampled share equals f). `check_BDR.R` checks one network with and one without missing species.
5. **BDR 1.0.18 with a model of 70 inputs** (a toy model trained with this training script): the 70th input, the lower edge of K, the warnings, and that a model with 69 inputs refuses missing species (tests of the package).

Not tested:

* Slurm itself, the modules on Habrok and PyTorch 2.7.1; the trial on Habrok is the test for this.
* **The production size**: the run times and the memory above are estimates, scaled from version 3 and from my sandbox. The merge of 401 pool files and the training on 40 million networks have not been run here.
* Whether the version 4 models are as good as version 3 on complete networks at this size. The pilot says yes at a size of 260,000 networks; the validation of this run measures it.
