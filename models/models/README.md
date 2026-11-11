# Trained models of `BDR_NN()`

This folder holds the trained neural networks that `BDR_NN()` uses to estimate the parameters of the birth-death-reticulation model from one phylogenetic network. They are **not** part of the R package (the folder is listed in `.Rbuildignore`), because each file is 5.3 MB and a package on CRAN must be small. Download a model once from R:

```r
library(BDR)
bdr_nn_download_model("species")      # or "population"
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
* Input: the 69 summary numbers of the network (`bdr_nn_features()`); output: a mixture of 8 normal distributions for the logarithms of the 7 parameters (the posterior).
* Prior: lognormal, per crown age; the central 95% interval is 0.1 to 100 for the completion rate, 1 to 1,000 for the subdivision rate, 0.01 to 10 for mu, 0.01 to 100 for mu_s, 0.001 to 10 for eta times K (both reticulation rates) and 10 to 1,000 for K. The posterior is relative to this prior; `BDR_NN()` returns it in the element `prior`.
* A report on the training and on how well the models recover known parameters is in the project documentation (`BDR_NN_lognormal_v3_results_README.md`).

## Adding a new version of a model

1. Save the new file here under the name `BDR_NN_<dd_type>_v<n>.rds` (with a new number `n`; never replace a published file) and add its checksum to `MD5SUMS` and to the table above.
2. Add the two rows (species and population) to the function `bdr_nn_models()` in `R/bdr_nn_download.R` of the package: the file name, the md5 checksum, the size in bytes and the `ref`.
3. Give the commit that holds the new files a tag with the name of `ref` (for version 3: `models-v3`) and push the tag. The package downloads the files from the address `https://raw.githubusercontent.com/rsetienne/BDR/<ref>/models/<file>`; a tag does not move, so the address of a published version keeps working.
