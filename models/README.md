# Trained models of `BDR_NN()`

This folder holds the neural network density models that `BDR_NN()` uses to estimate the parameters of the birth-death-reticulation model from one phylogenetic network. The model files are not included in the installed R package because the `models/` directory is excluded from package builds.

## Model families

The model IDs are `NSF_species`, `NSF_population`, `GM_species`, and `GM_population`. Since BDR 1.0.31 the neural spline flow (NSF) is the default of `BDR_NN()`; the Gaussian mixture (GM) is the alternative.

```r
library(BDR)
BDR_nn_download_model("NSF_species")     # the default model; or "NSF_population"
BDR_nn_download_model("GM_species")      # the alternative; or "GM_population"
```

The downloader asks where to save a model (or accepts `dest =` or `options(BDR.model_dir = "<folder>")`) and checks its checksum before keeping it. Without the `model` argument, `BDR_NN()` uses the newest NSF model of the right `dd_type` in the model folder. If no NSF model was downloaded it uses the newest GM model (also one saved under the names of BDR 1.0.20 and earlier) and says once per session that NSF is the default. To use GM while an NSF model is there, pass its ID, for example `BDR_NN(net, dd_type = "species", model = "GM_species")`. Up to BDR 1.0.30, GM was the default and NSF had to be chosen with `model = "NSF_species"`.

### GM files

| file | model ID | size (bytes) | md5 |
|---|---|---:|---|
| `BDR_NN_GM_species_v4.rds` | `GM_species` | 5,357,544 | `28fca524abfc993f928e8989ee8619b6` |
| `BDR_NN_GM_population_v4.rds` | `GM_population` | 5,357,992 | `0396f42921fa54d45f340808bad8cc05` |

### NSF files (the default model since BDR 1.0.31)

| file | model ID | size (bytes) | md5 |
|---|---|---:|---|
| `BDR_NN_NSF_species_v2.rds` | `NSF_species` | 4,057,208 | `c2dbf9ba80092b53f9721da0fdccec1b` |
| `BDR_NN_NSF_population_v2.rds` | `NSF_population` | 4,061,156 | `cf691f5c6bb84e8655d8042e74f70a60` |

The NSF training scripts are under `models/training/nsf_v1/` (the name of the training run). The networks were trained from the v4 simulation data with five ensemble members, six rational-quadratic spline flows per member, eight bins, and width 128. PyTorch is needed for training; prediction from a saved NSF model uses base R.

Version 2 is the only NSF version. The first NSF files, version 1 (BDR 1.0.29 to 1.0.31), held exactly the same networks (the same weights, input scaling, output scaling and prior) and gave the same posterior draws for the same seed; they differed only in the reference for the warnings about the input (below). Version 1 was removed in BDR 1.0.32. The checks in this section and in the comparison below were made with version 1; because the networks are the same, they hold for version 2.

Each model was checked on 100,000 held-out networks with 1,000 posterior draws per network. Across the seven parameters on all networks, NSF central 90% interval coverage ranged from 0.8986 to 0.9018 for species and 0.8965 to 0.9032 for population. Across sampling-fraction groups it ranged from 0.8932 to 0.9158 and 0.8902 to 0.9154, respectively; the below-0.2 groups contained 843 and 792 networks. The central 50%, 80%, and 95% intervals were also close to their nominal coverage.

The ten-bin rank histograms were close to uniform. The largest bin departure from 10% on all networks was 0.41 percentage points for species and 0.39 for population; the corresponding GM departures were 1.50 and 1.38 points. With 100,000 networks, some small NSF rank deviations are statistically detectable: the largest per-parameter chi-square statistics were 33.0 for species and 35.8 for population (9 degrees of freedom), despite the small bin-level departures. The below-0.2 sampling groups had 843 and 792 networks, so their coverage estimates are less precise. The average posterior-median bias across parameters ranged from -0.040 to +0.086 log10 for species and -0.044 to +0.086 log10 for population.

On the same 5,000 held-out rows used by the finalizer's density check, mean negative log density was 7.0388448 for NSF and 7.2153514 for GM (difference -0.17650655) for species, and 6.9001022 versus 7.0948041 (difference -0.19470189) for population. The maximum absolute R/PyTorch log-density differences were 0.0019894 and 0.0002295, respectively.


#### The reference for the warnings about the input

* **What the reference is.** `BDR_NN()` warns when a summary number of the network is outside the range of the reference networks, or when the network as a whole is far from them (its Mahalanobis distance is larger than that of 99.9% of the reference networks). It also warns when the sampling fraction is below, or the number of species above, that of every reference network.
* **Version 2** uses the first 500,000 training networks, as GM v4 does (`models/training/v4/validate_prod.R`). The NSF and GM v4 files have the same input scaling, so the reference of the GM v4 file of the same `dd_type` was copied exactly (also the range of the sampling fraction and of the number of species). `models/training/nsf_v1/build_nsf_model.R` makes the same reference from the training data.
* **The removed version 1** used 20,000 networks drawn from the held-out rows. With so few networks the range of each summary number is narrower than that of the training data (62 of the 70 inputs for species, 64 for population), so `BDR_NN()` warned "outside the range" for networks that are well inside the training data.

On the 12,000 networks of the comparison below (rebuilt from their seeds):

| warning | species: GM v4 | NSF v1 (removed) | NSF v2 | population: GM v4 | NSF v1 (removed) | NSF v2 |
|---|---:|---:|---:|---:|---:|---:|
| outside the range of the training networks | 0 | 8 | 0 | 1 | 15 | 1 |
| far from the training networks (Mahalanobis distance) | 3 | 3 | 3 | 2 | 3 | 2 |
| sampling fraction below that of every training network | 0 | 0 | 0 | 0 | 0 | 0 |
| more species than any training network | 0 | 0 | 0 | 0 | 0 | 0 |

Each number is a count of networks out of 6,000. NSF v2 and GM v4 warn for exactly the same networks.

### Independent comparison of NSF and GM v4 (BDR 1.0.30)

This comparison was made with NSF version 1, which has the same networks as version 2; only the row on the warning "outside the range" would differ (see the table above). 12,000 new networks (6,000 per model) were simulated exactly as the v4 training networks (`models/training/v4/prior_def.R`: the lognormal prior, sampling fraction 1 with probability 0.25 and otherwise uniform between 0.2 and 1, 8 to 1,000 tips), with seeds that no training or check set used. Both models were applied to the same networks, through `BDR_NN()` with 1000 draws per network. The loss is minus the natural logarithm of the density of the true parameters (z = ln parameter); lower is better.

| | species GM | species NSF | population GM | population NSF |
|---|---|---|---|---|
| mean loss | 7.321 | 7.128 | 6.965 | 6.762 |
| NSF minus GM (standard error) | | -0.192 (0.009) | | -0.203 (0.009) |
| share of networks where NSF has the lower loss | | 62.5% | | 64.0% |
| coverage of the 90% interval, range over the 7 parameters (0.898 expected) | 0.897-0.906 | 0.894-0.902 | 0.900-0.912 | 0.895-0.907 |
| error of the median, range over the parameters (log10) | 0.170-0.654 | 0.171-0.656 | 0.159-0.700 | 0.159-0.703 |
| largest rank-histogram chi-square (9 df; 16.9 is the 95% limit) | 55.9 | 20.0 | 69.0 | 21.8 |
| warning "outside the range of the training networks" | 0.00% | 0.13% | 0.02% | 0.25% |
| time of one `BDR_NN()` call with 1000 draws | 0.011 s | 0.18 s | 0.011 s | 0.18 s |

* NSF is better in every class of sampling fraction (most below 0.4: 0.29 to 0.42) and of network size.
* For single parameters the two give practically the same answer: the error of the median and the width of the 90% interval differ by at most 0.013 (log10) for every parameter. The gain of NSF is in the joint shape of the posterior (how the parameters depend on each other): on 600 further networks per model, the densities of the seven parameters one at a time account for only 0.04 to 0.05 of the gain (not significant), the dependence between them for 0.15 to 0.17. Its rank histograms are also closer to uniform, most of all for the two reticulation rates.
* The medians of NSF are somewhat higher for mu, mu_s and the reticulation rates (mean bias +0.03 to +0.09 in log10, GM -0.01 to +0.06).
* The NSF v1 files used 20,000 held-out networks as the reference for the warnings about the input, the GM files 500,000 training networks; this is why NSF v1 warned more often that a network is outside the range. NSF v2 has the reference of the GM file, and the warnings are the same.

Check a file with `md5sum -c MD5SUMS` (Linux and macOS) or `tools::md5sum()` in R.

## The version 3 GM models (removed in BDR 1.1.1)

* `BDR_NN_GM_species_v3.rds` and `BDR_NN_GM_population_v3.rds` (in the repository from BDR 1.0.7 to 1.1.0; md5 `372d44d948f6805a438e8a3ed04da237` and `e10a08da13f19d72a343783f147a8c29`) were removed in BDR 1.1.1. They were trained on complete networks only, so they cannot be used when species are missing. On complete networks GM v4 is as good (loss of v4 minus v3 on the same complete check networks: +0.000 for species and +0.022 for population, standard error 0.002), and NSF v2 is better than GM v4 (by about 0.15 to 0.18 on complete networks). So there was no reason left to use them.
* Trained on 10 million simulated networks per model, with 8 to 1,000 tips, using BDR 1.0.6; an ensemble of 5 networks per model, 200 passes over the data; made on 2026-11-08.
* Input: the 69 summary numbers of the network (`BDR_nn_features()`); output: a mixture of 8 normal distributions for the logarithms of the 7 parameters (the posterior).
* Prior (also the prior of GM v4 and NSF v2): lognormal, per crown age; the central 95% interval is 0.1 to 100 for the completion rate, 1 to 1,000 for the subdivision rate, 0.01 to 10 for mu, 0.01 to 100 for mu_s, 0.001 to 10 for eta times K (both reticulation rates) and 10 to 1,000 for K. The posterior is relative to this prior; `BDR_NN()` returns it in the element `prior`.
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
