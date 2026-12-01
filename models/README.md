# Trained models of `BDR_NN()`

This folder holds the trained neural networks that `BDR_NN()` uses to estimate the parameters of the birth-death-reticulation model from one phylogenetic network. They are **not** part of the R package (the folder is listed in `.Rbuildignore`, so `R CMD build` leaves it out), because each file is 5.3 MB and a package on CRAN must be small. Download a model once from R:

```r
library(BDR)
BDR_nn_download_model("species")      # or "population"
```

The function asks where to save the file (or use `dest =` or `options(BDR.model_dir = "<folder>")`), checks the file against the checksum that is stored in the package, and only then keeps it. `BDR_NN()` finds a downloaded model by itself when it is in the folder of the option `BDR.model_dir` or in the user data folder of R.

## The files

| file | model | size (bytes) | md5 |
|---|---|---|---|
| `BDR_NN_species_v3.rds` | `dd_type = "species"` | 5,336,548 | `372d44d948f6805a438e8a3ed04da237` |
| `BDR_NN_population_v3.rds` | `dd_type = "population"` | 5,337,284 | `e10a08da13f19d72a343783f147a8c29` |

`MD5SUMS` holds the same checksums; check a file by hand with `md5sum -c MD5SUMS` (Linux, macOS) or `tools::md5sum()` in R. **Do not change or recompress these files**: the package accepts a file only if its checksum is the stored one.

## What the version 3 models are

* Trained on 10 million simulated networks per model, with 8 to 1,000 tips, using BDR 1.0.6; an ensemble of 5 networks per model, 200 passes over the data; made on 2026-11-08.
* Input: the 69 summary numbers of the network (`BDR_nn_features()`); output: a mixture of 8 normal distributions for the logarithms of the 7 parameters (the posterior).
* Prior: lognormal, per crown age; the central 95% interval is 0.1 to 100 for the completion rate, 1 to 1,000 for the subdivision rate, 0.01 to 10 for mu, 0.01 to 100 for mu_s, 0.001 to 10 for eta times K (both reticulation rates) and 10 to 1,000 for K. The posterior is relative to this prior; `BDR_NN()` returns it in the element `prior`.
* A report on the training and on how well the models recover known parameters is in the project documentation (`BDR_NN_lognormal_v3_results_README.md`).
* The scripts that made them (simulation, merging, training of the 5 members, building of the model file, validation), with the settings, the random seeds and the commands to run them again on a Slurm cluster, are in the folder `training/`. Start with `training/README.md`.

## Version 4 (models for networks with missing species): not here yet

Since BDR 1.0.18, `BDR_NN()` has the argument `missnumspec` (the number of extant species that are not in the network). It needs a model with 70 inputs, trained on networks with missing species; the version 3 models above were trained on complete networks only and stop with an error when `missnumspec` is above 0. The scripts for the version 4 models are in `training/v4/` (start with `training/v4/README_HABROK.md`). When that run is done and checked, its two files will be added here as `BDR_NN_species_v4.rds` and `BDR_NN_population_v4.rds` (steps below); a version 4 model also works for complete networks.

## Adding a new version of a model

1. Save the new file here under the name `BDR_NN_<dd_type>_v<n>.rds` (with a new number `n`; never replace a published file) and add its checksum to `MD5SUMS` and to the table above.
2. Add the two rows (species and population) to the function `BDR_nn_models()` in `R/bdr_nn_download.R` of the package: the file name, the md5 checksum and the size in bytes (the column `ref` stays `"master"`).
3. Commit the files. No tag is needed. The package downloads a file from `https://raw.githubusercontent.com/rsetienne/BDR/master/models/<file>` and, if it is not found there (for example because the commit is only on `develop`), from `https://raw.githubusercontent.com/rsetienne/BDR/develop/models/<file>`. A file is kept only if its md5 checksum is the one stored in the package, so a branch that moves cannot give a wrong file. Note that `https://github.com/rsetienne/BDR/models/<file>` is not a file address on GitHub; the address of the file itself is the `raw.githubusercontent.com` one (the web page of the file is `https://github.com/rsetienne/BDR/blob/master/models/<file>`).
