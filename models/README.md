# Trained models of `BDR_NN()`

This folder holds the neural network density models that `BDR_NN()` uses to estimate the parameters of the birth-death-reticulation model from one phylogenetic network. The model files are not included in the installed R package because the `models/` directory is excluded from package builds.

## Model families

The model IDs are `GM_species`, `GM_population`, `NSF_species`, and `NSF_population`. GM is the implicit default for `BDR_NN()`; NSF must be selected explicitly with the `model` argument.

```r
library(BDR)
BDR_nn_download_model("GM_species")       # or "GM_population"
BDR_nn_download_model("NSF_species")     # or "NSF_population"
```

The downloader asks where to save a model (or accepts `dest =` or `options(BDR.model_dir = "<folder>")`) and checks its checksum before keeping it. `BDR_NN()` finds GM models in the configured model folder by default. To use NSF, pass its family-specific ID, for example `BDR_NN(net, dd_type = "species", model = "NSF_species")`.

### GM files

| file | model ID | size (bytes) | md5 |
|---|---|---:|---|
| `BDR_NN_GM_species_v3.rds` | `GM_species` | 5,336,548 | `372d44d948f6805a438e8a3ed04da237` |
| `BDR_NN_GM_population_v3.rds` | `GM_population` | 5,337,284 | `e10a08da13f19d72a343783f147a8c29` |
| `BDR_NN_GM_species_v4.rds` | `GM_species` | 5,357,544 | `28fca524abfc993f928e8989ee8619b6` |
| `BDR_NN_GM_population_v4.rds` | `GM_population` | 5,357,992 | `0396f42921fa54d45f340808bad8cc05` |

### NSF files

The NSF training scripts are under `models/training/nsf_v1/`. The NSF RDS files and their exact byte sizes and checksums are generated on Habrok. Add their metadata to the model registry and `models/MD5SUMS` before publishing them. PyTorch is needed for training; prediction from a saved NSF model uses base R.

`models/MD5SUMS` contains the registered GM checksums; they are unchanged by renaming the files. Check a file with `md5sum -c MD5SUMS` (Linux and macOS) or `tools::md5sum()` in R.

## What the version 3 models are

* Trained on 10 million simulated networks per model, with 8 to 1,000 tips, using BDR 1.0.6; an ensemble of 5 networks per model, 200 passes over the data; made on 2026-11-08.
* Input: the 69 summary numbers of the network (`BDR_nn_features()`); output: a mixture of 8 normal distributions for the logarithms of the 7 parameters (the posterior).
* Prior: lognormal, per crown age; the central 95% interval is 0.1 to 100 for the completion rate, 1 to 1,000 for the subdivision rate, 0.01 to 10 for mu, 0.01 to 100 for mu_s, 0.001 to 10 for eta times K (both reticulation rates) and 10 to 1,000 for K. The posterior is relative to this prior; `BDR_NN()` returns it in the element `prior`.
* A report on the training and on how well the models recover known parameters is in the project documentation (`BDR_NN_lognormal_v3_results_README.md`).
* The scripts that made them (simulation, merging, training of the 5 members, building of the model file, validation), with the settings, the random seeds and the commands to run them again on a Slurm cluster, are in the folder `training/`. Start with `training/README.md`.

## What the version 4 models are (since BDR 1.0.20)

* **For networks with missing species, and for complete ones.** Every extant species of a training network was in it with a probability f (f = 1 for a quarter of the draws, otherwise uniform between 0.2 and 1). The model has a 70th input, log(all extant species / species in the network); `BDR_NN(net, dd_type, missnumspec = <number of missing species>)` gives it. With `missnumspec = 0` (the default) the network is complete. The species in the network must be a random sample of the extant species.
* Trained on 40 million simulated networks per model (8 to 1,000 tips in the network), using BDR 1.0.18 and 1.0.19 (the same networks; 1.0.19 only makes the summary numbers faster for networks with very many hybridizations); an ensemble of 5 networks per model, 60 passes over the data; made on 2026-12-07 and 2026-12-08 on Habrok. Prior of the 7 parameters: the lognormal prior of version 3.
* **Checked on 100,000 held-out networks per model**: the 90% intervals of all seven parameters contain the true value in 0.896 to 0.910 of the networks in every class of sampling fraction from 0.2 to 1 (0.89 to 0.93 below 0.2, where there are few networks), and the posterior median of K is nearly unbiased (on average 0.02 to 0.04 too low in log10). On the same networks the version 3 models, which ignore missing species, underestimate K by about the sampling fraction (90% coverage of K 0.38 to 0.63 when species are missing). On the complete networks version 4 is as good as version 3 for the species model (the mean loss differs by +0.0003, standard error 0.0016) and very slightly worse for the population model (+0.022, standard error 0.002; the coverage and the error of K are the same as with version 3). Member 4 of the population model became unstable after pass 33 and kept the weights of that pass; it is kept in the ensemble (without it the ensemble would be 0.004 better). An independent check with the package itself (BDR 1.0.20, 3,500 new networks of both models, 2,359 of them with missing species) gave a coverage of the 90% interval of K of 0.900 and of the other six parameters 0.895 to 0.915.
* A report on the run is in the project documentation (`BDR_NN_v4_results_README.md`). The scripts that made the models are in `training/v4/` (start with `training/v4/README_HABROK.md`).

## Adding a model version

1. Give each new artifact a family-specific filename: `BDR_NN_GM_<dd_type>_v<n>.rds` or `BDR_NN_NSF_<dd_type>_v<n>.rds`. Never replace a published file.
2. Add its MD5 and byte size to `models/MD5SUMS` and the registry in `R/bdr_nn_download.R`. Set the model's architecture and the branch where the file is available.
3. The downloader checks the registered branch and configured fallbacks, and keeps a file only when its checksum matches the package registry.
