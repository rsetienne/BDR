# Train NSF models on Habrok

This directory adds a conditional Neural Spline Flow (NSF) as an alternative to BDR's Gaussian mixture density network (GM). It uses the v4 simulation files already produced by the BDR training pipeline: `X.bin`, `Z.bin`, and `dims.txt` under `models/training/v4/run/data_species` and `data_population`. It does not rerun the expensive simulations.

The saved result is a package model file (`.rds`) with base-R inference weights. Python and PyTorch are needed for training only. The package root overlay includes `R/bdr_nsf.R` and `R/bdr_nsf_dispatch.R`; both must be in the package's `R/` directory before the build and validation R scripts can run.

## Habrok steps

Run these commands from the BDR repository root on Habrok. The default module names match the current `models/training/v4/config.sh`; edit `config.sh` if Habrok's installed modules differ.

```bash
cd /path/to/BDR
module spider PyTorch
```

Try a small run first, using the existing v4 trial data:

```bash
MODE=trial bash models/training/nsf_v1/submit_nsf.sh
squeue -u "$USER"
```

Then submit production training:

```bash
bash models/training/nsf_v1/submit_nsf.sh
```

The arrays train member IDs `0` through `4` for each data type. Output goes to `models/training/v4/run/models_nsf/NSF_species_v1` and `NSF_population_v1`. Each member uses four CPU cores and up to 32 GB RAM by default; change `CPUS`, `MEMORY`, `WALLTIME`, or `PARTITION` when submitting if needed. The default checkpoint interval is one pass. Each Slurm job pauses itself after 1,380 minutes, safely below Habrok's 23:50 wall limit. Re-run `bash models/training/nsf_v1/submit_nsf.sh` after a paused job ends; finished members are skipped and unfinished members continue from their checkpoint.

`MODE=trial` selects `models/training/v4/trial`; `MODE=production` selects `models/training/v4/run`. To test outside Slurm, source `config.sh` with `NO_MODULES=1` and invoke `train_nsf.py` directly. Use a single small array/member when tuning the architecture; do not launch the production arrays until the trial completes and the output files look right.

## Build and validate the model files

After all five members finish, build and run the held-out density check with:

```bash
bash models/training/nsf_v1/finalize_nsf.sh
```

That script loads the configured R module, creates each RDS, checks held-out negative log density, compares the R and PyTorch log densities saved for each member, and prints the exact MD5 and byte size. The installed BDR package must include the NSF runtime. To run either step separately:

```bash
Rscript models/training/nsf_v1/build_nsf_model.R \
  species models/training/v4/run/data_species \
  models/training/v4/run/models_nsf/NSF_species_v1 \
  models/BDR_NN_NSF_species_v2.rds

Rscript models/training/nsf_v1/build_nsf_model.R \
  population models/training/v4/run/data_population \
  models/training/v4/run/models_nsf/NSF_population_v1 \
  models/BDR_NN_NSF_population_v2.rds
```

The builder reports each file's byte size and MD5. It takes its reference sample for the warnings of `BDR_NN()` from the first 500,000 training rows (since BDR 1.0.31; the removed v1 files used 20,000 held-out rows). The training folders keep the name of the training run (`NSF_<dd_type>_v1`); the model files are version 2. Then run the base-R density check on those held-out rows:

```bash
Rscript models/training/nsf_v1/validate_nsf.R \
  models/BDR_NN_NSF_species_v2.rds models/training/v4/run/data_species

Rscript models/training/nsf_v1/validate_nsf.R \
  models/BDR_NN_NSF_population_v2.rds models/training/v4/run/data_population

Rscript models/training/nsf_v1/validate_nsf_parity.R \
  models/BDR_NN_NSF_species_v2.rds models/training/v4/run/models_nsf/NSF_species_v1

Rscript models/training/nsf_v1/validate_nsf_parity.R \
  models/BDR_NN_NSF_population_v2.rds models/training/v4/run/models_nsf/NSF_population_v1
```

The validation reports mean held-out negative log density in the original `z = log(parameter)` coordinates and fails on non-finite values. Compare that metric against the GM model on the same held-out rows before choosing which architecture should become BDR's default. Do not register an NSF artifact until this check and posterior coverage checks pass.

## Model names in BDR

The intended IDs are `GM_species`, `GM_population`, `NSF_species`, and `NSF_population`. Keep the old GM checksums for their renamed RDS files; the NSF sizes and checksums are generated only after training. The package registry in `R/bdr_nsf_dispatch.R` must be updated before `BDR_nn_download_model("NSF_species")` can work.

