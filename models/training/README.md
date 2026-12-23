# How the version 3 models were made, and how to make them again

(Since BDR 1.1.1 the version 3 model files are no longer in the repository; see `../README.md`. The scripts here remain the record of how they were made, and `v4/` is built on them.)

Written 2026-11-11 (rewritten for BDR 1.0.13). This folder holds the scripts that made the two files that were in the folder above (`BDR_NN_species_v3.rds` and `BDR_NN_population_v3.rds`, later named `BDR_NN_GM_..._v3.rds`), the settings and random seeds they used, and what has and has not been tested. The folder is not part of the R package (`models/` is listed in `.Rbuildignore`).

## 1. Short answer

There is **no single script**. The models were made by a chain of scripts that ran on the Habrok cluster (Slurm): simulate networks, merge them, train 5 networks per model, build the model file, check it. One command starts the whole chain for both models: `bash submit_nn.sh production`. It was run on Habrok in the version 3 run of 8 November 2026.

| folder | what it is | when to use it |
|---|---|---|
| `current/` | The same chain, rewritten for the current package (BDR 1.0.9 or later; no package version is written into the scripts). It has its own instructions, `current/README_HABROK.md`. | **To make the models again.** |
| `v4/` | **Version 4** (since BDR 1.0.18): the same chain for networks with **missing species** (every extant species in the network with a probability between 0.2 and 1), with a 70th input (log of all extant species / species in the network), 40 million training networks per model, 60 passes, and a validation per class of sampling fraction against the version 3 models. Its own instructions: `v4/README_HABROK.md`. It was run on Habrok on 7 and 8 December 2026 (BDR 1.0.18 and 1.0.19); its two models are the files `BDR_NN_species_v4.rds` and `BDR_NN_population_v4.rds` in the folder above (since BDR 1.0.20; `nn_validate.sh` wrote them as `BDR_NN_<...>_production.rds`), and the checks are summarized in the folder above, `models/README.md`. | To make the models for `BDR_NN(..., missnumspec)` again. |
| `as_run_BDR_1.0.6/` | The scripts exactly as they were run on Habrok, together with BDR 1.0.6 (`BDR_1.0.6.tar.gz`), the package version of that run. | As the record of what made the published models. These scripts do **not** work with a current BDR (BDR 1.0.9 renamed its functions from `bdr_...` to `BDR_...`). |

Both folders are complete copies; you can delete the one you do not need. The "information analysis" of the original run (which of the 69 summary numbers carry information) is not needed for the models; its scripts are only in `as_run_BDR_1.0.6/`, and the analysis is described in the project report `BDR_NN_lognormal_v3_results_README.md`. An earlier version of this folder had a third folder `updated_for_BDR_1.0.9/`; it is replaced by `current/` and can be deleted.

## 2. The steps of the chain

All settings are in `config.sh` (`MODE=trial` is a tiny test, `MODE=production` the real run). The prior is in `prior_def.R`.

| step | scripts | what happens | production settings |
|---|---|---|---|
| 1. Simulate | `nn_sim.sh`, `sim_task.R`, `prior_def.R` | For every draw: the 7 parameters are drawn from the lognormal prior, a network is simulated (crown age 1, both crown lineages survive) with `BDR_sim_tes()`, and kept if it has 8 to 1,000 tips. For a kept network the seed, the 7 parameters and the 69 summary numbers are stored. A simulation is stopped when more than 2,000 species are alive. | 101 tasks per model. Tasks 0 to 99 keep 100,000 networks each, so **10 million training networks per model**; task 100 keeps 20,000 **held-out check networks** that are never used for training. |
| 2. Merge | `nn_merge.sh`, `merge_stream.R` | The pool files become two plain binary files (`X.bin`: networks times 69 numbers; `Z.bin`: networks times 7 transformed parameters), without holding everything in memory. | about 7 minutes and 9 GB of memory per model (measured) |
| 3. Train | `nn_train.sh`, `train_mdn.py` (PyTorch) | One member of the ensemble per job. Each member is a network with 4 layers of 256 units that gives a mixture of 8 normal distributions (full covariance) for the 7 parameters on the log scale. Adam, batch size 1,024, the learning rate falls in a straight line from 0.001 to 0 over **200 passes**, gradient clip 10, **no early stopping**; the weights of the pass with the lowest validation loss are kept. About 9.8 million networks are used for training and 200,000 for validation. | **5 members per model**, 4 CPU threads each, 7 to 9 hours per member (measured). |
| 4. Build and check | `nn_validate.sh`, `check_r_vs_torch.R`, `validate_prod.R` | The 5 members are put together into the R model file with BDR's own function. `check_r_vs_torch.R` compares the log density from R and from PyTorch for test points. `validate_prod.R` scores the 20,000 check networks with the code that users run (`BDR_NN()`). | 3 minutes |
| 5. Report | `nn_report.sh`, `report_prod.R`, `plot_results.R`, `collect_results.sh` | Tables and figures of the validation, and one results tarball. | |

`nn_validate.sh` copies the finished model to `BDR_NN_<species or population>_production.rds`. In the original run that file is the one in the folder above, under the name `BDR_NN_<...>_v3.rds` (the notes of BDR 1.0.8 record that the two checksums in `MD5SUMS` of the folder above are those of the version 3 run).

Random seeds, so that everything can be regenerated:

* **Networks.** Task `t` of a model uses the seeds `base + t * 5,000,000 + 1, 2, 3, ...`, with `base` = 800,000,000 for the species model and 1,400,000,000 for the population model. Each stored network keeps its seed; `set.seed(seed)`, the prior draw and the simulation regenerate it.
* **Members.** Member `k` (0 to 4) is trained with `torch.manual_seed(1000 + k)` and the same number for numpy; the numpy generator also decides which networks go to validation.

Software named in `config.sh`: R 4.5.1 (Habrok module `R/4.5.1-gfbf-2025a`) and PyTorch 2.7.1 (module `PyTorch/2.7.1-foss-2024a-CUDA-12.6.0`, used on CPU). The training logs in the results file of the run print the exact versions.

## 3. Cost

Measured in the version 3 run (from the Slurm report): simulation 51 core-hours for both models, training 309 core-hours (10 members of 7 to 9 hours on 4 cores each), merge and validation together under 1 core-hour. So about **360 core-hours for the two models**. Expected wall-clock time: about one day, because the 10 members run side by side.

## 4. To run it again

The full instructions are in `current/README_HABROK.md`. In short, on Habrok, in a checkout of the repository on `/scratch`:

```
cd /scratch/$USER/<repository>/models/training/current
bash install_BDR.sh                # once, on an interactive node: installs the package from the repository and tests it
bash check_environment.sh          # looks at the modules; prints OK or WRONG
bash submit_nn.sh trial            # a tiny run of the whole chain, a few minutes; look at the result first
bash submit_nn.sh production       # the real run
bash status_nn.sh production       # how far it is
bash compare_with_published.sh production      # afterwards: compares the new models with the published ones
```

## 5. What differs between `current/` and `as_run_BDR_1.0.6/`

* **Function names.** The four scripts that call BDR functions (`sim_task.R`, `check_r_vs_torch.R`, `validate_prod.R`, and the test at the end of the installation) use `BDR_...` instead of `bdr_...`; nothing else in them changed.
* **No package version in the scripts.** `config.sh` accepts any installed BDR of version 1.0.9 or later; `install_BDR.sh` installs BDR from the repository (or from a tarball or folder you name); the new `check_BDR.R` stops with `WRONG` if a function is missing or if the test network and its 69 numbers are not the expected ones.
* **`train_mdn.py` has a correction made after the training of the models.** It affects only the diagnostic file `check_marg_nll.txt` (the loss of each parameter alone): the first version computed an inverse in single precision, which crashed three variants of the information analysis and gave "not a number" for some networks. In the training itself the function is not used, and the project notes report that on the trial data the total loss is identical in the two versions.
* **No information analysis** in `current/` (not needed for the models): `info_collect.R`, `make_variants.py`, `nn_info*.sh`, `submit_info*.sh` and `nn_finish.sh` are left out; the report job now also collects the results.
* **New:** `check_BDR.R`, `compare_models.R`, `compare_with_published.sh`, `README_HABROK.md`, `.gitignore`.
* `README_HABROK_LOGNORMAL_v3.md` in `as_run_BDR_1.0.6/` is the corrected text of the original instructions; the scripts of that folder are byte-for-byte those of the original package `BDR_NN_lognormal_v3.tar.gz`. `MD5SUMS` lists the checksum of every file here.

## 6. What has been tested, and what not (2026-11-11, my sandbox: R 4.3.3, PyTorch 2.15.0 on 2 CPU cores, no Slurm)

Tested:

1. **All scripts parse** (shell, Python and R): no syntax error.
2. **The simulation gives the same networks with the old and with the current package** at the production seeds: 1,500 networks for each of four seed ranges (the first training task and the check task, for both models), 6,000 networks in all. Identical: the seed, the 7 parameters, the number of tips, the reticulation counts and the 69 summary numbers (largest difference 0), and the numbers of rejected draws. This shows the first link of the chain for those networks only; it does not show it for all 20 million.
3. **The whole chain ran from beginning to end with the current package at the trial size** (3 pool files per model, 4,500 networks, 4,000 for training; 1 member of 3 passes per model): simulation, merge, training with PyTorch, building the model file, the check of R against PyTorch (largest difference of the log density 8.9e-07 and 1.2e-06), validation, report, results tarball. I ran it once with `run_local.sh` and once with `submit_nn.sh` in which `sbatch` was replaced by a small stand-in script (this tests the order of the jobs, the dependencies and the arguments; it does not test Slurm).
4. **The rewritten chain gives the same result as the original chain at the trial size.** I ran the original scripts of `as_run_BDR_1.0.6/` with BDR 1.0.6 on the same trial seeds. `X.bin`, `Z.bin`, `dims.txt`, the files of the standardization and the trained weights are **byte-for-byte identical** to those of `current/` with the current package, for both models, and the two model files are identical in every field (weights, standardization, reference sample for the range warnings, prior); the only differences are the creation time and the package version that are stored in the `info` field. This is the evidence that the rewrite changes nothing in what the chain computes.
5. **Training with the same software on the same machine is repeatable:** two runs of `current/` gave identical weights.
6. **The new helper scripts:** `install_BDR.sh` from a repository folder (a copy of the repository layout) built and installed BDR and ended with `OK`; `check_BDR.R` stops with `WRONG` and exit code 1 for BDR 1.0.6 (all 9 functions missing); `check_environment.sh` ran with the `module` command replaced by a stand-in; `compare_models.R` runs, and reports `IDENTICAL` for two identical models.

Not tested:

* **Slurm itself and the module names on Habrok** (`R/4.5.1-gfbf-2025a`, `PyTorch/2.7.1-foss-2024a-CUDA-12.6.0`), and PyTorch 2.7.1: I used PyTorch 2.15. The trial on Habrok is the test for this.
* **The production size:** memory, run times, the 200 passes. The scripts are those that ran on Habrok; only the changes listed in section 5 were made. **I cannot guarantee that the production run works on Habrok;** the trial run there (a few minutes) will show whether the scripts, modules and package work together before you spend 360 core-hours.
* **Whether a new production run gives the same weights as the published models.** On another machine or with another PyTorch I do not expect identical files: training uses 4 threads in single-precision arithmetic, and the sum order can differ between machines and PyTorch versions; over 200 passes such differences grow. This is my expectation, not a test; item 5 shows only the same-machine case at the trial size. The training networks would be the same (item 2), and the seeds of the members are fixed. `compare_with_published.sh` shows how different the new models are.
* `plot_results.R` with production-size results, and the Slurm tables of `collect_results.sh` (they need Slurm reports in the logs).

## 7. Not in this folder

* The 10 million simulated networks per model (about 2.8 GB of `X.bin` per model): they are regenerated from the seeds.
* The results of the run (training histories, validation, figures, the Slurm report): `nn_production_v3_results.tar.gz` on the Drive folder. The check on 2 million new networks per model: `nn_check2M_production_v3_results.tar.gz`.
* The original packages, from which `as_run_BDR_1.0.6/` was made: `BDR_NN_lognormal_v3.tar.gz` (md5 `4c7f39f7d20e52f459dcd1b0ceba2f05`), and the fix `BDR_NN_lognormal_v3_fix.tar.gz` (its files are in `current/`).
