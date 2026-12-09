# Making the two BDR_NN models again on Habrok (scripts for the current package)

Written 2026-11-11. These scripts make the two model files of the folder `models/` (`BDR_NN_species_v3.rds` and `BDR_NN_population_v3.rds`) again, with the current version of the package (BDR 1.0.9 or later; tested with the code of 1.0.12). Read `../README.md` first for what was and was not tested.

## 1. What the chain does

For each of the two models: simulate 10 million training networks and 20,000 held-out check networks from the prior; write them into two binary files; train 5 networks (the members of the ensemble) with PyTorch; put the members into one model file with the package's own R function; check the model on the check networks. The settings (`config.sh`) are those of the run that made the published models: 10 million networks per model, 200 passes, no early stopping, the same random seeds.

## 2. Once: get the files and install the package

Habrok needs the scripts and the package. The simplest way is to run the scripts inside a checkout of the whole repository, on `/scratch` (the scripts write their results into their own folder; `.gitignore` there keeps git from listing them):

```
cd /scratch/$USER
git clone <your repository> BDR_repo          # or copy the repository folder here
cd BDR_repo/models/training/current
srun --time=01:00:00 --cpus-per-task=2 --mem=4GB --pty bash      # an interactive node: R packages are compiled
bash install_BDR.sh                # builds and installs BDR from the repository (three folders up) and the R packages it needs; ends with the test check_BDR.R
bash check_environment.sh          # looks at the modules (R, PyTorch); every line should say OK; the first import of PyTorch can take minutes
exit
```

* `install_BDR.sh` ends with `OK: the package fits these scripts.` If it says `WRONG`, do not submit anything: the line above it says what differs (a missing function or other numbers from the test simulation).
* If you copy only this folder (without the repository), give the package: `bash install_BDR.sh /path/to/BDR_x.y.z.tar.gz` (a tarball from `R CMD build`, or the built tarball of the release).
* Start every script with `bash`. A file with Windows line endings (CR LF) fails with `$'\r': command not found`; the file `../.gitattributes` prevents it for a checkout from git.
* R module and PyTorch module are named at the top of `config.sh` (`R/4.5.1-gfbf-2025a`, `PyTorch/2.7.1-foss-2024a-CUDA-12.6.0`); `module spider R` and `module spider PyTorch` show what exists today. If you change them, the networks stay the same but the trained weights can differ slightly (section 6).

## 3. A small run first (a few minutes)

```
bash submit_nn.sh trial            # the whole chain with tiny sizes: 4,000 training networks, 3 passes, 1 member per model
bash status_nn.sh trial            # how far it is
```

When it has finished (`status_nn.sh` shows `validation: done` for both models and `report: done`), look at `trial/check_r_vs_torch_species.log` (the log density of R and of PyTorch must agree: a difference below 1e-5), and at `trial/val_species.log` (a table with the accuracy). In my test on a computer with the current package and PyTorch 2.15, the numbers were: 4,500 networks per model (4,000 for training, 500 held out), difference R against PyTorch 8.9e-07, held-out loss 13.73 (species model) and 13.76 (population model). On Habrok the loss should be close to those numbers; the trial is only a test of the scripts, not a good model.

If something fails, the logs of every job are in `logs/` (`nn_sim_...`, `nn_merge_...`, `nn_train_...`, `nn_val_...`).

## 4. The real run (about one day, 360 core-hours)

```
bash submit_nn.sh production
bash status_nn.sh production       # again and again; also: squeue --me
```

* It submits, for each model, 101 simulation tasks (tasks 0 to 99: 100,000 networks each; task 100: the 20,000 check networks), the merge, 5 training tasks of 4 cores and up to 23 hours, the validation, and at the end one report job that also collects all results into `nn_production_v3_results.tar.gz`.
* A step starts only if the step before it ended without error. A task that failed can be run again (`bash submit_nn.sh production` again skips the finished pool files and the finished members; if jobs of the first submission are still in the queue it refuses and tells you so; if only the validation or the report is missing, use `bash submit_validation.sh production`).
* Measured in the run of the published models: simulation 51 core-hours for both models, merge about 7 minutes and 9 GB per model, training 7 to 9 hours per member (10 members), validation 3 minutes.
* Do not start the production run in a folder that already holds an earlier production run (the folder `run/` would be reused).

## 5. After the run: are these the published models?

```
bash compare_with_published.sh production       # needs the published models in the folder models/, two levels up (or PUBLISHED=<folder>)
```

For each model it prints (1) for every member the largest difference between the weights of the new and the published model and whether they are identical, and (2) the loss on the 20,000 check networks of the new run for both models, their difference and its standard error. The check networks are the same as those of the published run because the seeds are the same. The result files are `run/compare_species.log` and `run/compare_population.log`. The model files themselves are `BDR_NN_species_production.rds` and `BDR_NN_population_production.rds` in this folder; the validation tables are in `run/val_<model>.log` and in the results tarball.

## 6. What to expect: the same networks, and probably not bit-identical weights

* **The simulated networks are regenerated exactly** from the seeds (they do not depend on Habrok or PyTorch). I verified it for 6,000 networks of the production seeds, between BDR 1.0.6 (the version of the published run) and the current package.
* **Training with the same software on the same machine is repeatable:** two runs of the trial gave bit-for-bit identical weights.
* **On another machine, or with another PyTorch, the weights will probably differ a little**, because the sums in single precision are added in a different order, and in 200 passes of 9,570 steps such differences grow. Then the new models are as good as the published ones in the statistical sense, not identical files. `compare_with_published.sh` shows how different they are; a difference of the mean loss that is small compared with the differences between the 5 members of one ensemble (see `summary.json` and the validation log) is what to expect. This is my expectation, not a test: I have not trained a production model.
* To get independent new models (a replicate), change `SEED_BASE_SPECIES` and `SEED_BASE_POPULATION` in `config.sh`; keep each base below about 1,600,000,000 (R accepts seeds only up to 2,147,483,647, and a run uses up to base + 500,300,000).

## 7. The files

| file | what it is |
|---|---|
| `config.sh` | all settings (trial and production), seeds, modules, library |
| `install_BDR.sh`, `check_BDR.R`, `check_environment.sh` | installation and tests, run by hand once |
| `submit_nn.sh` | submits the whole chain; `submit_validation.sh` only the validation and report; `status_nn.sh` shows progress; `run_local.sh` runs the trial without Slurm (for a test on another computer) |
| `nn_sim.sh`, `sim_task.R`, `prior_def.R` | step 1: simulation (the prior is in `prior_def.R`) |
| `nn_merge.sh`, `merge_stream.R` | step 2: merge into `X.bin`, `Z.bin` |
| `nn_train.sh`, `train_mdn.py` | step 3: training of one member |
| `nn_validate.sh`, `check_r_vs_torch.R`, `validate_prod.R` | step 4: build the model file, check, score the check networks |
| `nn_report.sh`, `report_prod.R`, `plot_results.R`, `collect_results.sh` | step 5: tables, figures, one results tarball |
| `compare_with_published.sh`, `compare_models.R` | comparison of the new models with the published ones |
