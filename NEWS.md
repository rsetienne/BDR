# BDR 1.1.2

* Add a Habrok training pilot for a graph neural network conditioned neural spline flow in `models/training/gnn_nsf_pilot/`. It compares against a matched tabular NSF baseline and the package NSF v2 on fresh held-out simulations; the pilot does not add a package inference model.

# BDR 1.1.1

* **The GM version 3 models are removed.** `models/BDR_NN_GM_species_v3.rds` and `models/BDR_NN_GM_population_v3.rds` are deleted, and removed from the list of models of `BDR_nn_download_model()` and from `models/MD5SUMS`; `BDR_nn_download_model("GM_species", version = "v3")` now stops with "no model with version 'v3' is known". They were trained on complete networks only (69 inputs), so they could not be used when species are missing. On complete networks GM v4 is as good (loss of v4 minus v3 on the same complete check networks +0.000 for species and +0.022 for population) and NSF v2, the default, is better than GM v4. The models that remain are NSF v2 (the default) and GM v4.
* `BDR_NN()` still accepts a model with 69 inputs that you give it yourself (as a file or a model object), and still refuses `missnumspec > 0` for it.
* The help pages of `BDR_NN()` and `BDR_nn_download_model()`, the vignette and `models/README.md` no longer offer version 3. The scripts that made the stored results of the vignette (`inst/extdata/BDR_vignette_precompute.R` and `..._population.R`) now take the NSF v2 model files, because the version 3 files they used are no longer available. The training scripts of version 3 stay in `models/training/` as the record of how those models were made.

# BDR 1.1.0

The minor version number goes up because the neural network estimation changed in a way that users of 1.0.20 (the version on `master` and `develop`) will notice: there are now two families of trained models, the neural spline flow (NSF) is the default, and the model IDs of `BDR_nn_download_model()` are new. The likelihood, the simulator and the other functions are unchanged. In short, from 1.0.20 to 1.1.0 (details in the entries of 1.0.21 to 1.0.32 below):

* **Two model families for `BDR_NN()`** (1.0.21): the Gaussian mixture (GM) of 1.0.20, and the neural spline flow (NSF), trained on the same simulated networks (`models/training/nsf_v1/`). Both are evaluated in base R.
* **NSF is the default** (1.0.31). Without the `model` argument, `BDR_NN()` uses a downloaded NSF model; it uses GM when no NSF model was downloaded (with a note once per session), or when you ask for it with `model = "GM_species"` or `model = "GM_population"`. On 12,000 new simulated networks NSF gave the true parameters a higher density than GM for 62 to 64% of the networks; one parameter at a time the two models give practically the same estimates and intervals (1.0.30, `models/README.md`).
* **New model IDs** (1.0.21): download with `BDR_nn_download_model("NSF_species")`, `"NSF_population"`, `"GM_species"` or `"GM_population"`. The IDs `"species"` and `"population"` of 1.0.20 no longer work. Model files that 1.0.20 downloaded (`BDR_NN_species_v4.rds` and so on) are still found and used as GM models (1.0.30).
* **The model files:** NSF `v2` (since 1.0.31; it compares a network with 500,000 training networks before it warns that the network is outside the training data, as GM v4 does) and GM `v3` and `v4`.
* **`BDR_NN()` says which model it used** (`model_family`, `n_members`, and a line in `print()`; 1.0.30).
* **The vignette** shows NSF; its stored neural network results were made with NSF v2 (1.0.31).

New in this version:

* **The help pages are made by roxygen2** from the comments in the R files, like all other help pages of the package; up to 1.0.31 the pages of `BDR_NN()`, `BDR_nn_download_model()` and `BDR_nn_features()` were written by hand. Three things that the hand-written pages had and the comments lacked were added to the comments: the aliases `print.bdr_nn` and `summary.bdr_nn` (so that `?print.bdr_nn` finds the page of `BDR_NN()`), the sentences on where downloaded models are found, that all rates are per crown age and which function computes the summary numbers, and the list of the 69 summary numbers in the page of `BDR_nn_features()`.
* **Fix in the help page of `BDR_NN()`:** an unescaped percent sign ("central 95% interval") made R read the rest of that line as a comment, so the explanation of the lognormal prior stopped after "95". It is now written `95\%`.
* The changes of 1.0.32 (the removal of the NSF v1 files from the registry, `models/MD5SUMS` and the documentation) are included; on GitHub only the deletion of the two files had been committed.
* **Downloads look on `master` first**, then on `develop`, as in 1.0.20 (on the `NSF` branch they looked there first).
* **Versions before 1.1.0 should no longer be used.** BDR 1.0.20 and earlier download the GM models under the names `BDR_NN_species_v4.rds` and so on; these files are no longer in the repository (they were renamed in 1.0.21), so those versions can no longer download a model. Update to 1.1.0 and download a model again with `BDR_nn_download_model("NSF_species")` or `("NSF_population")`.

# BDR 1.0.32

* **NSF version 1 removed.** The files `BDR_NN_NSF_species_v1.rds` and `BDR_NN_NSF_population_v1.rds` are deleted from `models/` and from the registry and `models/MD5SUMS`. They held exactly the same networks as version 2 and gave the same posterior draws for the same seed; they differed only in the reference for the warnings about the input (20,000 held-out networks instead of 500,000 training networks), which made them warn "outside the range" for networks that lie inside the training data. So there was no reason to use them. `BDR_nn_download_model("NSF_species", version = "v1")` now stops with "no model with version 'v1' is known". A v1 file that is still in a folder chosen by the user is not deleted by the package (and `BDR_NN()` without `model` would use it only if no v2 file is there; its draws are those of v2); downloading v2 into the user data folder of R removes v1 there, as for every older version.
* The documentation (`models/README.md`, the help page of `BDR_nn_download_model()`, the vignette) and the training scripts and notes (`models/training/nsf_v1/`: the calibration and finalize scripts, `README_HABROK.md`, `HABROK_RUNBOOK.md`, `CALIBRATION.md`) now name version 2 only. The folder `models/training/nsf_v1/` and the training folders `NSF_<dd_type>_v1` on the cluster keep their names: they are the name of the training run, not of a model file. The checks that were made with version 1 (calibration on 100,000 held-out networks, the comparison with GM v4) hold for version 2, because the networks are the same.

# BDR 1.0.31

The neural spline flow (NSF) is now the default model of `BDR_NN()`, and its warnings about the input use the same reference networks as the Gaussian mixture (GM).

* **NSF version 2 model files** (`BDR_NN_NSF_species_v2.rds`, `BDR_NN_NSF_population_v2.rds`). They hold the networks of version 1, unchanged, with another reference for the warnings that a summary number of the network is outside the range of the training networks, or that the network as a whole is far from them (Mahalanobis distance). Version 1 used 20,000 held-out networks; version 2 uses the first 500,000 training networks, as GM v4 does. NSF v1 and GM v4 scale the inputs in the same way (the same means and standard deviations), so the reference of v2 is that of GM v4, copied exactly, together with the range of the sampling fraction and of the number of species. The posterior draws of v2 are identical to those of v1 for the same seed; only the warnings differ. On the 12,000 comparison networks of 1.0.30 the warning "outside the range" now comes for 0 of the 6,000 species networks and 1 of the 6,000 population networks (0% and 0.02%), instead of 8 and 15 (0.13% and 0.25%) with v1; NSF v2 and GM v4 now warn for exactly the same networks (details in `models/README.md`). The build script `models/training/nsf_v1/build_nsf_model.R` now makes this reference, and `finalize_nsf.sh` saves a rebuild as v2. The v1 files stay registered and can still be downloaded with `version = "v1"`.
* **NSF is the default.** Without the `model` argument, `BDR_NN()` uses the newest NSF model of the right `dd_type` in the model folder. If no NSF model was downloaded, it uses the newest GM model, as before, and says once per session that NSF is the default and how to download it. When no model at all is found, the error message names `BDR_nn_download_model("NSF_species")` first and GM as the alternative.
* **What changes for existing code.** A call with `model = "GM_species"` (or a GM file or model object) gives the same result as before. A call without `model` gives the NSF result when an NSF model has been downloaded; before, it gave the GM result. Pass `model = "GM_species"` or `model = "GM_population"` to keep GM. Why NSF: on 12,000 new networks NSF gave the true parameters a higher log density (by 0.19 and 0.20 on average, standard error 0.009) and was better for 62% and 64% of the networks; the estimates and intervals of single parameters are practically the same for both (BDR 1.0.30).
* **Vignette.** It shows NSF as the default. The neural network results stored for it (the small and the large example, the 60 simulated networks of Section 9 and the population example) were made again with the NSF v2 models by the new script `inst/extdata/BDR_vignette_refresh_nn.R`; before, they came from the GM v3 models. The 60 networks of Section 9 are now simulated before they are estimated, so they no longer depend on the model; they are therefore other networks than before (407 of 420 intervals contain the truth, against 410 of 420 before). One sentence of Section 7 was corrected to the new result: the ML estimate of `lambda_s0` is closer to the truth than the NSF median.
* **Help pages, `models/README.md`.** The argument `model` of `BDR_NN()` and the help page of `BDR_nn_download_model()` describe NSF as the default; the examples download NSF first.
* **Tests** for the new choice of the model: an NSF file is taken before any GM file, the newest NSF version first; without NSF the newest GM model is taken with a note that comes once; the error message without a model; the registry with the v2 files; the stored vignette results are NSF results.

# BDR 1.0.30

The neural spline flow (NSF) models are ready for use: the code that chooses between GM and NSF is cleaned up, the NSF code has its own tests, the NSF sampler is about twice as fast, `BDR_NN()` says which model it used, and model files downloaded with BDR 1.0.20 or earlier are found again. The results of the GM models are unchanged, and the NSF draws are the same as in 1.0.29 up to rounding (at most 1e-13 in the logarithm of a draw).

* **Every function is defined once.** In 1.0.21 to 1.0.29 the file `R/bdr_nsf_dispatch.R` redefined `BDR_nn_forward()`, `BDR_nn_logp()`, `BDR_nn_sample_i()`, `BDR_nn_load_model()`, `BDR_nn_find_model()` and `BDR_nn_no_model_message()`, which were also defined in `R/bdr_nn.R` and `R/bdr_nn_download.R`; this worked only because R reads the files in alphabetical order. The Gaussian-mixture functions are now `BDR_nn_forward_GM()`, `BDR_nn_logp_GM()` and `BDR_nn_sample_i_GM()`, and the functions without suffix choose between GM and NSF. `BDR_nn_logp_GM()` now also works for a single network (it failed for one row).
* **Old file names are found.** BDR 1.0.8 to 1.0.20 saved the GM models as `BDR_NN_species_v4.rds` and so on, with the same bytes as the renamed `BDR_NN_GM_species_v4.rds`. Since 1.0.21 they were no longer found, so `BDR_NN()` stopped with "No trained GM model" for a user who had downloaded a model before. Both names are now accepted (the GM name first); an NSF file is still never used unless it is asked for.
* **`BDR_NN()` says which model it used**: the result has the new elements `model_family` (`"GM"` or `"NSF"`) and `n_members`, and `print()` shows them.
* **Faster NSF sampling.** For the draws of one network the summary numbers are the same for every draw, so their part of the first layer of each spline flow is computed once, and two row-wise `apply()` calls are replaced by faster equivalents. A call of `BDR_NN()` with an NSF model and 1000 draws takes about 0.18 seconds instead of 0.29 (a GM model: 0.011 seconds).
* **Comparison of NSF v1 and GM v4 on 12,000 new networks** (6,000 per model, simulated exactly as the v4 training networks with seeds that no training or check set used; 1000 draws per network; the same networks for both models). See `models/README.md` for the tables.
  * The log density of the true parameters is higher with NSF by 0.192 (species, standard error 0.009) and 0.203 (population, standard error 0.009) on average; NSF is better for 62% and 64% of the networks, in every class of sampling fraction and network size, most at low sampling fractions (0.29 to 0.42 below a sampling fraction of 0.4). This agrees with the check on Habrok (0.177 and 0.195 on 5,000 held-out networks).
  * The one-parameter results are practically the same: the error of the posterior median and the width of the 90% interval differ by at most 0.013 in log10 for every parameter, and both models are calibrated (coverage of the 90% interval 0.894 to 0.907 for NSF and 0.897 to 0.912 for GM; 0.898 expected with 1000 draws). The rank histograms are closer to uniform with NSF, most clearly for the reticulation rates (chi-square 7 to 20 against 33 to 69 for GM). The medians of NSF are somewhat higher for mu, mu_s and the reticulation rates (bias +0.03 to +0.09 in log10 against -0.01 to +0.06 for GM).
  * So the gain of NSF is in the shape of the joint posterior (how the parameters depend on each other), not in narrower intervals for single parameters. On 600 further networks per model (4000 draws each, the density of each parameter alone estimated from the draws), the one-parameter densities of the true values gain 0.048 (species, standard error 0.037) and 0.042 (population, 0.025) summed over the seven parameters, and the dependence between the parameters gains the rest, 0.17 and 0.15 of the 0.21 and 0.20 of the joint density on these networks.
  * The NSF models warn "outside the range of the training networks" for 0.1 to 0.25% of the networks (GM: 0 to 0.02%), because their reference sample is 20,000 held-out networks instead of 500,000 training networks; the warning is about the input, not the estimate.
* **Tests:** the new file `tests/testthat/test-bdr-nn-nsf.R` writes a small NSF member with random weights in the format of the training script and checks reading it, the spline transformation and its inverse, the log-determinant against a numerical Jacobian, that the density integrates to 1, sampling with one draw, building a model file, `BDR_NN()` with an NSF model as object, file and model ID, the refusal of the other `dd_type`, and the lookup of old and new file names. One test of `test-bdr-nn-download.R` that still expected the message of 1.0.20 is corrected (it failed in 1.0.29).

# BDR 1.0.29

* Register the validated NSF v1 model files for download, with their checksums and byte sizes. Include the singleton-draw shape fix for NSF posterior sampling. The model README records held-out density, parity, calibration, and residual-bias results.

# BDR 1.0.28

* Fix NSF posterior sampling when an ensemble member receives a single draw.

# BDR 1.0.27

* Add a resumable NSF/GM posterior calibration validator for held-out v4 networks, reporting interval coverage and rank histograms.

# BDR 1.0.26

* Fix NSF model building when parsing manifests with two-field metadata rows and three-field layer rows.

# BDR 1.0.25

* NSF Slurm tasks automatically submit a checkpoint-based continuation when a member reaches the configured training pause. The default 23-hour pause is chained through new Slurm jobs.

# BDR 1.0.24

* Compute NSF training means and standard deviations in bounded row chunks, avoiding the large temporary arrays created by a full-matrix float64 standard deviation calculation.

# BDR 1.0.23

* **Reduce NSF training memory use.** Standardize the production arrays in place to avoid allocating several extra full-size copies of the 40-million-row inputs.

# BDR 1.0.22

* **Fix NSF Slurm jobs on Habrok.** Array tasks now load their configuration from the shared checkout instead of Slurm's temporary script spool directory. NSF path overrides use NSF_RUN and NSF_OUT_ROOT, avoiding accidental reuse of the v4 workflow's RUN and OUT_ROOT.

# BDR 1.0.21

## Neural spline flow models

BDR_NN now supports the Gaussian mixture (GM) and Neural Spline Flow (NSF) model families. Download models with the explicit IDs `GM_species`, `GM_population`, `NSF_species`, or `NSF_population`; the old `species` and `population` downloader IDs are removed. Calls to `BDR_NN()` use GM by default; select NSF with the `model` argument. GM model files are renamed to include the `GM` family name without changing their contents or MD5 checksums. NSF artifacts become downloadable after their model files, sizes, and checksums are registered.

# BDR 1.0.20

The trained models of version 4 (for networks with missing species) are now in the repository and are what `BDR_nn_download_model()` fetches by default, and `BDR_newick2net()` no longer shortens short branches into hybridization nodes to zero. Nothing else changes: the simulation, the likelihood and the results of `BDR_NN()` with a given model file are the same as in 1.0.19.

* **The version 4 models.** `models/BDR_NN_species_v4.rds` and `models/BDR_NN_population_v4.rds` are in the repository (not in the package: `models/` is in `.Rbuildignore`), with their checksums in `models/MD5SUMS` and in the list of the package (`BDR_nn_models()`). `BDR_nn_download_model()` now fetches version 4 unless `version = "v3"` is given; as before, a file is kept only if its checksum agrees, and in the user data folder of R the older version of that model is removed when the newer one is saved there. `BDR_NN()` uses the newest version that it finds. With a version 4 model, `BDR_NN(..., missnumspec = m)` gives the posterior for a network in which `m` extant species of the clade are missing; the version 3 models still refuse `missnumspec > 0`. Until the `develop` branch is merged into `master`, the files are found on `develop` (the download tries `master` first and then `develop`).
* **How the version 4 models were made.** The training of 1.0.18 (`models/training/v4/`): per model 40 million simulated networks (sampling fraction 1 with probability 0.25, otherwise uniform between 0.2 and 1), 100,000 check networks, 5 members of 60 passes each, simulated with BDR 1.0.18 and 1.0.19 on the Habrok cluster (647 core hours in total for both models).
* **How good they are**, on 100,000 held-out networks per model: the central 90% interval of K contained the true K in 0.894 to 0.910 of the networks in every class of sampling fraction (complete; 0.8 to 1; 0.6 to 0.8; 0.4 to 0.6; 0.2 to 0.4; below 0.2), and the intervals of the other six parameters in 0.888 to 0.928; the posterior median of K is on average 0.02 to 0.04 too low on the log10 scale. The version 3 models, used on the same networks as if they were complete, contain the true K in only 0.38 to 0.63 of the networks with missing species. On complete networks the two versions are about equally good: the mean loss (minus the log posterior density at the true parameters) of version 4 minus that of version 3 is +0.000 for the species model (standard error 0.002) and +0.022 for the population model (standard error 0.002). One of the five members of the population model (member 4) stopped improving after pass 33 and the best pass was kept, as in version 3; without that member the population ensemble would be 0.004 better. The forward pass in R and in PyTorch agree to 2.7e-4 in the loss.
* **Fix: `BDR_newick2net()` keeps short branches into hybridization nodes** (reported by a user). Up to 1.0.19 every branch shorter than `tol` times the root age (default `tol = 1e-6`) that ended in a reticulation node was taken to have length zero: the node at its upper end got the age of the reticulation node and became an attachment node. That is right for the two branches into an introgression node, which have length zero, but not for a hybridization node, whose two incoming branches have a positive length. `BDR_network_check()`, which takes only branches below 1e-8 times the root age as zero, then refused the network. Example: `((A:1.0000005,(B:1)#H1:0.0000005):1.9999995,(#H1:1,C:2):1);` was refused and is now read with a hybrid branch of length 5e-7. Now a branch into a hybridization node keeps its length however short it is; only the branches into an introgression node are set to zero. In the same way, an internal node that is younger than `tol` times the root age is no longer moved to the present (which made its branches to the tips zero); only tips within that distance of the present are moved there. When the two paths from the root to a hybridization node differ by less than `tol` times the root age, the node is placed at the end of the first path, as before, or at the end of the longer path if a branch into it would otherwise lose half or more of its length.
* **Checked:** 240 networks simulated with `BDR_sim()`, written with `BDR_net2newick()` and read back (the network of the extant species and that of all lineages of each, and 60 of them also with the branch lengths rounded to 6 digits): 4 networks of extant species, each with 1,300 to 2,100 reticulations and a branch of 1e-7 to 1e-6 times the root age into a hybridization node, were refused by 1.0.19 and are now accepted, with the node types of the simulation. All other networks of extant species are read exactly as by 1.0.19. The six published networks of the package are read as before and their log-likelihoods are unchanged; `melampodium` and `wheat` are refused by the checker in both versions for the same documented reason (zero-length branches into hybridization nodes in the published figures).
* **The trained models are not affected:** the networks of the training and of the validation are simulated and summarized directly, without Newick text.
* **Tests:** the new file `tests/testthat/test-newick-short-branches.R` (the example above, two short branches to tips, a short branch on the longer path, the error for a zero-length hybrid branch and the unchanged treatment of introgression); in `tests/testthat/test-bdr-nn-download.R`, version 4 is the default of `BDR_nn_download_model()` and version 3 is fetched when it is asked for.

# BDR 1.0.19

`BDR_nn_features()` is now fast also for networks with very many hybridizations. The summary numbers are exactly the same as before; only the time changes. Nothing else changes.

* **Why.** Three of the 69 summary numbers are the mean, the maximum and the sum of the fraction of the tips below each hybridization node. Up to 1.0.18 this fraction was found by a search down the network from every hybridization node, so the time grew with (number of hybridization nodes) x (number of nodes). Draws from the far tail of the training prior can give networks with hundreds of thousands of hybridizations: in the version 4 production run, task 364 of the species model drew a network (seed 282,082,765: eta_tilde_h = 2801, K = 1366) with 645 tips, 505,518 hybridizations and 1,012,325 nodes. Its simulation took one second; the search would have taken days, so the task could not finish within its time limit (and would not have finished when submitted again, because the same seed gives the same network). In the same task, two more networks with 28,097 and 48,364 hybridizations took 57 and 290 seconds.
* **What changed.** For a network in which (hybridization nodes) x (nodes) is above 2e7, the tips below every node are now kept as a bit set (31 tips per integer) and built from the children upwards in one pass (internal function `BDR_nn_tips_below()`); a tip that can be reached along several paths is counted once, as before. The network above takes 9 seconds, the two others 0.5 and 0.9 seconds. Smaller networks are computed as before.
* **Checked:** the summary numbers are identical (`identical()`, every digit) with the two methods on 3,003 networks simulated as in the version 4 training (2,402 from the prior, 601 with 30 times the hybridization rate; up to 13,788 hybridizations), on the two slow networks above, and on the six published networks of the package. So the networks of the version 4 run that were already simulated with 1.0.18 need not be simulated again.
* **Tests:** the new file `tests/testthat/test-bdr-nn-features-fast.R` (a small network in which a tip can be reached along two paths, node numbers in any order, more than 31 tips, 24 simulated networks with up to very many reticulations and the six published networks with both methods, and a network with 7,569 hybridizations).

# BDR 1.0.18

`BDR_NN()` can now be used for networks with missing species, with a model that was trained for them, and the training scripts for such models (version 4) are in the repository. Nothing else changes: the simulation, the likelihood and the results of `BDR_NN()` for complete networks are the same as in 1.0.17.

* **New argument `missnumspec` of `BDR_NN()`** (default 0): the number of extant species of the clade that are not in the network, as in `BDR_loglik()`. The species in the network must be a random sample of the extant species. A model trained with missing species has a 70th input, `log((tips + missnumspec) / tips)` (0 for a complete network), and the lower edge of K becomes `tips + missnumspec - 1` (K cannot be below the number of extant species minus 1). `BDR_NN()` warns when the sampling fraction of the network is below the smallest one of the training networks, or when the clade has more extant species than any training network. The result has the new elements `missnumspec`, `n_extant` and `sampling_fraction`; `print()` shows them when species are missing.
* **The published models (version 3) refuse `missnumspec > 0`.** They were trained on complete networks only. On simulated networks with missing species they underestimate K by about the sampling fraction: their 90% interval of K contained the true K in 64% of the networks when 10% of the species were missing and in 47% when half were missing (species model; the population model behaves in the same way), and the completion rate, mu and the introgression rate are underestimated as well. With `missnumspec = 0` they give exactly the same draws as in 1.0.17.
* **Model files with 70 inputs.** `BDR_nn_build_model()` accepts a reference matrix with 70 columns (the 69 summary numbers and the 70th input) and then stores the names of the 70 inputs and the range of the sampling of the reference networks (element `sampling`: the smallest sampling fraction, the largest number of extant species, and the share of complete networks); it refuses a reference matrix whose number of columns differs from the number of inputs of the trained network. The internal functions `BDR_nn_posterior()` and `BDR_nn_outside_range()` take 69 or 70 columns. A pilot (260,000 training networks, species model) showed that a model with this input is calibrated at sampling fractions from 0.3 to 1 (the 90% intervals of all seven parameters contained the true value in 0.896 to 0.916 of the networks) and is as good on complete networks as a model of the same size trained on complete networks only (difference of the mean loss -0.002, standard error 0.016); see the project notes `BDR_NN_missing_species_pilot_README.md`.
* **Training scripts of version 4** in `models/training/v4/` (not part of the package; `models/` is in `.Rbuildignore`): the Slurm chain of version 3 with networks with missing species (sampling fraction 1 with probability 0.25, otherwise uniform between 0.2 and 1), 40 million training networks per model (4 times version 3, so that about as many complete networks are in it as in the whole of version 3), 100,000 check networks, 60 passes, a training script that needs half the memory and can continue a member that stopped at the time limit of its job, and a validation by class of sampling fraction that also scores the published version 3 models on the same networks. See `models/training/v4/README_HABROK.md`. The models of this run are not in the package or the repository yet.
* **Tests:** the new file `tests/testthat/test-bdr-nn-missing.R`, with a tiny toy model with 70 inputs (`tests/testthat/nn_toy70`, trained by the version 4 training script): the forward pass of R against PyTorch, the model file, the 70th input and the lower edge of K in `BDR_NN()`, the refusal of `missnumspec > 0` by a model with 69 inputs and the unchanged draws for `missnumspec = 0`, invalid values of `missnumspec`, the two new warnings and the range check with 70 columns.

# BDR 1.0.17

The simulator can now leave species out of the sample. Nothing else changes: the likelihood, the neural-network estimate and every stored result are the same as in 1.0.16, and with the default every simulation gives the same network for the same seed as before.

* **New argument `sampling_fraction` of `BDR_sim()`** (default 1). Every extant species is in the sample with this probability, independently of the others (incomplete sampling at random, the situation that `missnumspec` describes in `BDR_loglik()` and `BDR_ML()`). A species that is not in the sample has no tip in the network of the extant species (`tes`); that network is built as if the species had gone extinct at the present. In the network of all lineages (`tas`) its lineages end at the present with the label `m` and the number of the species (no cross in `plot()`). The survival of the clade is judged on the sampled species: for a crown, both crown lineages must have at least one species in the sample. The result has three new elements: `sampling_fraction`, `n_extant` (all extant species) and `n_missing` (those not in the sample).
* **The same for the fast simulator** that makes the training networks of `BDR_NN` (the internal function `BDR_sim_tes()`, argument `sampling_fraction`; it now also returns `n_sampled`, the number of tips, next to `n_extant`, the number of all extant species). This is the simulator for a new training of the neural network with missing species.
* **No change for complete sampling.** The random numbers for the sampling are drawn only when `sampling_fraction` is below 1. Checked: 120 simulations of the fast simulator and 50 of `BDR_sim()` (C++ and R) give exactly the same networks in 1.0.16 and 1.0.17.
* **Tests:** the new file `tests/testthat/test-sampling.R` checks that the default uses no extra random numbers, that the species outside the sample are in `tas` and not in `tes`, that both crown lineages keep a sampled species, that the C++ and R pruning agree, that the share of sampled species is the sampling fraction (both engines), and that invalid fractions are refused.

# BDR 1.0.16

The likelihood is computed in a new way that is many times faster and needs far less memory, and the plot of a network draws the crosses differently. The model and the likelihood are not changed: the log-likelihoods are the same as in 1.0.15 up to the tolerance of the computation. Everything of 1.0.15 and earlier is still in it.

* **New default method: `methode = "uniformization"`** (argument of `BDR_loglik()` and `BDR_ML()`). Between two nodes of the network the state follows a linear system of differential equations with a constant matrix. Up to 1.0.15 this system was solved step by step by a Runge-Kutta stepper (`"odeint::runge_kutta_fehlberg78"`). Uniformization writes the solution as a sum: the state after 0, 1, 2, ... events of a clock that ticks at the largest rate of the system, each weighted with the Poisson probability of that number of ticks. One term costs one evaluation of the right-hand side. All numbers that are added are positive or zero, so no digits are lost and no step size has to be found. The sum stops when the rest is provably below the relative tolerance (`pars2[5]`, `tolint[2]` of `BDR_ML()`; values between 1e-16 and 1e-3 are used; the absolute tolerance is not used). In the ten cases below it needs 3.0 to 5.5 times fewer evaluations of the right-hand side than the stepper (median 4.3), and about 2.2 times fewer in a case with very large rates (subdivision rate 729). The conditioning (`cond = 1` or `2`) is computed with the same method. The methods of 1.0.15 are all still there.
* **`rhs = "direct"` was rewritten and is now the default for the methods in C++** (new value `rhs = "auto"`, the default: `"direct"` for `"uniformization"` and the odeint methods, `"tables"` for `"lsoda"`, `"analytical"` and the SciPy methods, which need the tables). The direct right-hand side computes every term of the equation from the state itself instead of from tables that R builds for every state and every term. It existed since 1.0.2 but was slower per evaluation than the tables; now it is faster. It uses that every term moves a whole block of states (the states with the same observed lineages) to another block with a fixed shift of the numbers of unobserved species, and that the coefficients are the same for all blocks with the same numbers of observed lineages of each type; so the coefficients are a few short arrays, and every term is a loop over consecutive elements. Blocks in which the state is zero are skipped. In 1.0.15, building the tables in R took about two thirds of the time of a likelihood in the case that was profiled, and almost all of the memory.
* **How much faster, how much less memory.** Ten cases (five simulated networks of 6 to 9 tips, both `dd_type`s, `nmax` 10 and 20, the installed package, one evaluation in a fresh R process): the default of 1.0.16 was 6 to 29 times faster than the default of 1.0.15 (median 19 times; for example 15.0 s became 0.75 s), and the memory that the likelihood needed on top of R itself went from 41 to 2573 MB down to 2 to 29 MB. The log-likelihoods differ by at most 3.7e-10. For a network of 11 species and two reticulations with `nmax = 24`: 21.6 s and 3.9 GB became 1.6 s and about 0.1 GB. With conditioning (`cond` 1 or 2; six cases) a likelihood was 4 to 16 times faster. The equations of the conditioning are solved with the new method too (about 4.7 times faster than before), but their right-hand side was not rewritten, and they are now the larger part of the time when `cond` is 1 or 2.
* **Checked against 1.0.15:** 504 log-likelihoods on 168 simulated networks of 2 to 9 tips (seven parameter sets, both `dd_type`s, with and without conditioning, a missing species, the uniform root state): the same 42 are `-Inf` in both versions, and the other 462 differ by at most 1.3e-9 (median 8e-11).
* **More accurate where the rates are very large.** At the end of the search with four free parameters of the vignette (subdivision rate 729) the log-likelihood with the tolerances of `BDR_ML()` is now -28.5415225; three methods with strict tolerances give -28.5415225, and the stepper of 1.0.15 with the same tolerances was off by 1e-7 to 3e-5.
* **Other methods:** the odeint methods now also use the direct right-hand side by default (so they need little memory too), and the tables in C++ store their indices in 4 instead of 8 bytes.
* **`plot()` of a network (`plot.bdrnet()`): a cross marks an extinction.** The cross is now drawn in the color of the branches (`col.tree`, black) with a thick line; it was gray. A cross is drawn only where a lineage ends before the present: the extinction of a species, or of one subpopulation of a species that lives on. The end of an unsampled subpopulation of an extant species, which is at the present, no longer has a cross, because that subpopulation is alive; its label keeps the color `col.extinct` (gray), which tells it from the sampled tips. The legend has one entry for the cross, "extinction (cross)" (it was "extinct or unsampled lineage (cross)"). The return value of `plot()` has the new attributes `"crosses"` (node, position and what went extinct) and `"legend"` (the legend entries).
* **What the labels of a simulated network mean** is now in the help pages of `plot.bdrnet()` and `BDR_sim()` and in the captions of the two figures of the vignette that show a simulation. A label is a letter and a number. `t` and the number of a species: a tip at the present if the species is extant, a cross where the species went extinct; the extinction of a species with two subpopulations ends both at the same moment, so it has two crosses with the same label. `x` and the number of a subpopulation that went extinct while its species lives on. `u` and the number of a subpopulation of an extant species that is not the sampled one. The labels themselves are not changed.
* **Vignette `BDR-introduction`:** Section 5 explains the new method; the times in the text and in the two tables of `nmax` were measured again with this version (one evaluation for the two example networks takes 0.05 to 0.3 seconds instead of 1 to 6 seconds), and the three maximum likelihood searches were repeated (40, 10 and 70 seconds instead of 5.8, 3.8 and 7.5 minutes; the same estimates, to the precision of the search). The new script `inst/extdata/BDR_vignette_refresh_times.R` does this; the other stored results are unchanged. The captions of the two figures of a simulation explain the labels and the cross.
* **Tests:** the new file `tests/testthat/test-uniformization.R` compares the uniformization with the matrix exponential of the generator matrix for both right-hand sides, tests the two numbers that it needs (the largest rate, and a bound of the column sums of the matrix, against their exact values), special cases (no time, a zero vector, all rates zero, a long interval, very large numbers), the effect of the tolerance, and the likelihood against the other methods for networks with and without reticulations, both `dd_type`s, conditioning, a missing species and the uniform root state. `tests/testthat/test-plot.R` tests the color and the legend entry of the crosses, that there is one at every extinction and none at an unsampled subpopulation, and what the labels `t`, `x` and `u` of simulated networks stand for.
* **Explored and not used:** a Chebyshev series instead of the Poisson sum needed about as many evaluations for short intervals and gave wrong results for long ones (errors up to 1e-5 and more), so it is not in the package.

# BDR 1.0.15

No model, likelihood or stored result changes, and the default solver is the same as before. This version adds two optional solvers that run in Python. Everything of 1.0.14 and earlier is still in it.

* **New values of the argument `methode` of `BDR_loglik()` and `BDR_ML()`: `"scipy::dop853"` and `"scipy::expm_multiply"`.** The dynamics between two nodes of the network are the solution of a linear system of differential equations, `dQ/dt = A Q`. R builds the equations as arrays (as for the C++ solver); these methods give the arrays to Python, where `inst/python/bdr_scipy.py` makes a SciPy sparse matrix of them (once for every operator, not at every interval) and propagates the state with `scipy.integrate.solve_ivp` (explicit Runge-Kutta of order 8, `"DOP853"`, with `atol` and `rtol` as for the other solvers) or with `scipy.sparse.linalg.expm_multiply` (the action of the matrix exponential on the state, to rounding error; `atol` and `rtol` are not used). The conditioning probabilities (`cond = 1` or `2`) are solved with the same method. They cannot be combined with `rhs = "direct"` (that is only for the odeint methods). The new code is in `R/bdr_python.R` and `inst/python/bdr_scipy.py`.
* **They are optional.** They need the R package `reticulate` (now in `Suggests`), a Python that it can find, and the Python modules NumPy and SciPy (SciPy 1.4 or later). Without these the package works as before, and a call with a SciPy method stops with a message that says what is missing. The new exported function **`BDR_python_available()`** tells whether the SciPy methods can be used; it also runs a small calculation in Python to check that the numbers pass correctly between R and Python (`reticulate` 1.35, the version that I tested with, does not work together with NumPy 2: the function then says so and the SciPy methods are not used).
* **Same results, but not faster.** On 10 cases (5 simulated networks of 6 to 9 tips, `nmax` 10 and 20, both `dd_type`s) the log-likelihoods of the SciPy methods differ from those of the default by at most 1.5e-10. The default C++ solver was faster in all 10 cases: one evaluation with `"scipy::dop853"` took 1.1 to 1.9 times as long (median 1.3) and with `"scipy::expm_multiply"` 1.1 to 2.6 times as long (median 1.5). The solver itself is not the slow part: for one stretch of time on a system of 236,544 states the DOP853 solver of SciPy took 2.3 s and the C++ stepper 5.6 s. But a likelihood has to send the arrays of every system to Python and make a sparse matrix of them, and that costs more than it saves. The Python methods are therefore meant as an independent check of the C++ solver and for working from Python, not for speed. These times are for the installed package; with `devtools::load_all()` the C++ code is compiled without optimization and the default method is several times slower, which makes a comparison meaningless.
* **Tests:** the new file `tests/testthat/test-python.R` checks that the Python matrix equals the generator matrix of R, that the SciPy methods give the same log-likelihood as the default, `"lsoda"` and `"analytical"` for networks with and without reticulations, for both `dd_type`s, with a missing species and with conditioning, and that the messages are clear when Python cannot be used. The tests that need Python are skipped when it is not available.
* **Vignette `BDR-introduction`:** a short paragraph in Section 5 on the choices of `methode`, with a chunk that runs only when Python is available.

# BDR 1.0.14

No model, likelihood or stored result changes. This version changes the look of the plots and of the vignette, and the text that two print methods print. Everything of 1.0.13, 1.0.12 and 1.0.11 is still in it.

* **`plot()` of a simulation (`plot.bdrsim()`, `which = "both"`) now draws the network of all species (`tas`) on the left and the network of the extant species (`tes`) on the right** (it was the other way round). The titles are shorter ("All species (tas)", "Extant species only (tes)"), so that they fit above a narrow panel.
* **Labels that are easier to read.** `plot.bdrnet()` has two new arguments: `cex.legend` (text size of the legend, default 0.85, was fixed at 0.7) and `mar` (the margins; the default `NULL` keeps the margins of the device; the vignette uses `mar = c(4.5, 1, 3, 1)` because a network has no vertical axis). The label of an extinct or unsampled tip now starts a little further from its cross, so that the two do not touch. The room at the right of the network is made as wide as the longest label needs, so that a label is not cut off when `cex` is large or the plot is narrow (plots in which the labels fit already are unchanged). A plot that has extinct or unsampled tips has a legend entry for the cross.
* **The carrying capacity `K` is printed in italics** in the labels of the figures (`plot()` of a `BDR_NN()` result: the marginal and the pairs plot), as in the equations.
* **Printing a simulation or a neural-network result uses lines of at most about 90 characters.** `print()` of a simulation (`BDR_sim()`) prints the summary of each of the two networks on a line of its own. `print()` of a `BDR_NN()` result breaks its first line and the line with the explanation of the columns.
* **Vignette `BDR-introduction`:** the two-panel figures `sim-plot` and `pop-plot` show `tas` on the left and `tes` on the right, are taller and narrower, and use larger labels; the text of the axes of all figures is larger (the numbers on the axes are not changed); `K` is in italics in all figures; the captions of the two figures that compare the neural network with maximum likelihood say which parameters were fixed at their true values in the maximum likelihood analysis; figure and table captions are left-aligned with a small indent at both sides instead of centered; and the code and printed output of the chunks no longer need a horizontal scrollbar (lines are at most about 90 characters; the code is the same, only broken into several lines).
* **Tests:** `tests/testthat/test-plot.R` tests the italic `K`, that `plot()` of a simulation draws `tas` before `tes`, that `mar` is restored and that the room for long labels grows, and that printing a simulation gives lines that fit on a page. Found by these tests and fixed before release: the legend of a plot with only extinct tips and no reticulation would have failed.
* **Documentation (not in the package):** the written-out right-hand side of the master equation in `main.tex` (all terms, with the terms for tracked lineages), compared numerically with the terms that the package builds.

# BDR 1.0.13

* **`plot()` of a network (`plot.bdrnet()`) no longer draws extra square markers.** When a network has both hybridizations and introgressions, the square markers of the introgressions were chosen with a TRUE/FALSE index that was shorter than the vectors of coordinates (the end points of the hybridizing subpopulations come after the nodes) and was recycled over them, so one or two extra squares appeared at the ends of subpopulations (57 of 600 random networks). The markers are now chosen with `which()`, drawn from a data frame that `plot()` also returns as the attribute `"squares"` (node number and position, like the attribute `"bars"`), and a new test checks that there is exactly one square per introgression. Nothing else in the drawing changes, and no coordinate returned by `plot()` changes.
* **`R CMD check` NOTE removed:** `setNames()` (used in `R/bdr_terms.R`) is now imported from `stats` (`importFrom(stats, setNames)`).
* **Tests:** the three tests that required a plot to be silent (`expect_silent()`) now list the text and the call of every warning or message of the plot when they fail (the helper `expect_plot_silent()` in `tests/testthat/test-plot.R`). They failed on R-devel with the message "Actual noise: warnings"; the text of that warning was not available, so this version makes it visible if it is still there.
* **Not part of the package:** the folder `models/training/` of the repository now has the scripts that make the two models again, rewritten for the current package (`models/training/current/`, with its own README); see `models/training/README.md`.

# BDR 1.0.12

* **Vignette: two figures were shown as plain text when the vignette was built from the Rmd on some computers.** The captions of the figures `pop-plot` (`dd_type = "population"`) and `nn-pairs` (`which = "pairs"`) contained double quotes. knitr copies a caption into the `alt="..."` text of the image tag. Some versions of knitr do not escape a quote there, so the tag ended at the first quote and the whole tag (`<img src=... alt=...`) appeared as text in the HTML. The captions now use single quotes. Nothing else changed: no function, no model, no stored result.
* **Tests:** the new file `tests/testthat/test-vignette-source.R` reads the vignette source and fails if any figure caption contains a double quote.

# BDR 1.0.11

* **A hybridization is drawn differently by `plot()` (`plot.bdrnet()`).** The subdivision before a hybridization is an ordinary black split. The two subpopulations that hybridize run on, each in a slot of its own along its normal route, as black branches to the age of the hybridization. Only at that age a vertical line in the reticulation color joins them, and the hybrid species starts from the round marker in the middle of that line. Before, the branches were drawn bent towards the hybrid. The marker is exactly in the middle of the line whenever that is possible: when the two subpopulations are neighbors in the drawing the clade of the hybrid is put between them, and otherwise it is moved to the middle if the rows there are free (no other branch, line or tip label to the right of the line). When other lineages are in the way, the marker is on the line but not in the middle; in a rough count on 100 simulated networks (210 hybridizations in the networks of the extant species, 273 when extinct lineages are included, one fixed set of parameter values) the marker was in the middle for 62% (51% with extinct lineages); this is a property of the drawing of those networks, not of the model. The order of the two daughters of a node has no meaning, so `plot()` chooses it to make the lines short and to avoid crossings; the new argument `reorder = FALSE` keeps the order of the network. The square marker of an introgression is moved along its dashed line when a branch runs through its place, and the legend now has room of its own under the tree (before, it could lie over a branch). The return value of `plot()` has the new attribute `"bars"` (lowest and highest position of the line of each hybridization). The networks are not changed, only the drawing.
* **Greek letters in figures.** Wherever a figure prints the name of a rate, `lambda`, `mu`, `eta` and their variants (for example `lambda_s0`, `mu_s`, `eta_h`, `eta_tilde_i`) are now printed as the Greek letters with subscripts. This holds for `plot()` of the result of `BDR_NN()` (the pairs plot and the marginal histograms) and for all figures of the vignette. The parameters in the code, in tables and in the printed output are unchanged. The carrying capacity `K` stays `K`.
* **The vignette `BDR-introduction` has a new Section 10, a second worked example for `dd_type = "population"`:** simulation, plots, the exact likelihood for several `nmax`, maximum likelihood, slices of the likelihood and the neural network of the population model (downloaded with `BDR_nn_download_model("population")`). The sections after it are renumbered (11 = using your own data, 12 = reproducing the stored results). The maximum likelihood search with four free parameters does not converge for this network; the vignette shows this as it is (the path of the search, and a check that the high log-likelihood at its end is not a computation error) and then estimates three parameters. The stored results (`inst/extdata/BDR_vignette_results.rds`) have a new element `population`, made by the new script `inst/extdata/BDR_vignette_precompute_population.R` (about 15 minutes); the file is about 0.4 MB. The species results in it are unchanged.
* **Tests:** the new file `tests/testthat/test-plot.R` tests the Greek labels, the plotting of the example networks, of simulated networks with both `dd_type`s (with and without extinct lineages, with and without `reorder`), the position of the hybrid in the middle of its line, and that no branch crosses that line in the example of the vignette. `tests/testthat/test-vignette-data.R` tests the new `population` element.

# BDR 1.0.10

* **New vignette `BDR-introduction`** (`vignette("BDR-introduction", package = "BDR")`). It explains the model in plain words, shows how to simulate with `BDR_sim()` (both `dd_type`s; plots of the network of
  the extant species and of all lineages; the effect of the carrying capacity and of the reticulation rates), how to read and write networks, what the likelihood is, and then follows one example from
  start to end: a network with 9 species is simulated, its parameters are estimated by maximum likelihood (`BDR_ML()`, four parameters free) and with the neural network (`BDR_NN()`, all seven), and the two are compared
  with the truth; a second network with 91 species is estimated with the neural network only; and 60 simulated networks show how close the neural network gets to known parameters. It has 13 figures (network plots,
  slices of the likelihood, the two plots of `BDR_NN()`, posteriors against ML and truth, truth against estimate) and builds in about 7 seconds.
  The parts that are too slow to run while the vignette is built, or that need the trained models, which are not in the package, are read from `inst/extdata/BDR_vignette_results.rds` (about 0.3 MB): the maximum likelihood fit
  (about 6 minutes), the slices of the likelihood, the likelihood for several values of `nmax`, the neural-network results and the 60-network test. The script that makes this file, `inst/extdata/BDR_vignette_precompute.R`, uses only functions of the package
  and fixed seeds; the vignette says so. If a trained model has been downloaded on the computer that builds the vignette, the `BDR_NN()` calls of the vignette are run live with it instead of being read from the file.
  The packages knitr and rmarkdown are added to `Suggests` and `VignetteBuilder: knitr` to `DESCRIPTION`. Not a validation: the 60-network test uses parameters drawn from ranges that were chosen for the vignette, not from the prior of the trained models.
* **R CMD check warning "Missing link or links in documentation object 'bdr_ML.Rd': '[DDD]{optimizer}'" removed.** DDD exports the function `optimizer` but has no help page with that name, so the link could not be resolved. The two links to it in the help page
  of `BDR_ML()` are removed (the text still names `DDD::optimizer` as plain code).
* **R CMD check warning "Found '__sprintf_chk', possibly from 'sprintf' (C), Object: 'bdr_odeint.o'" removed.** The function `integrate_adaptive()` of Boost.odeint, which the solver called, contains a check for repeatedly failing steps that calls `std::sprintf`
  to build its error message. `src/odeint_helper.h` now has its own loop (`integrate_adaptive_loop()`), a line-by-line copy of what `integrate_adaptive()` does for a controlled stepper (the same trial steps, the same step-size control, the same limit of 500 failed trials for one step),
  with a fixed error message. Evidence that nothing changes: for 12 simulated networks (6 for each `dd_type`, 5 to 9 tips), 5 solvers (4 odeint steppers and `lsoda`) and 2 settings of the tolerances, 120 log-likelihoods were computed with 1.0.9 and with this version; the 116 that could be computed
  (4 `lsoda` calls ran out of memory, in both versions, with the same message) are identical to the last bit. `nm` shows no `sprintf` in the compiled object any more. Not tested: the error path itself (500 failed attempts to find a step size); I could not make the solver reach it. If it is reached, the error is now a
  `std::runtime_error` with the message `ODEINT::integrate: max number of iterations exceeded (500): a new step size was not found`, which R reports as an error.
* **R CMD check note on the usage line of `BDR_sim()` (longer than 90 characters)** removed by writing the usage on several lines.
* **Not part of the package:** `models/README.md` in the repository still used the old lower-case names (`bdr_nn_download_model`, `bdr_nn_features`, `bdr_nn_models`) after the rename of version 1.0.9; it now uses the new names.

# BDR 1.0.9

* **All function names now start with the upper-case prefix `BDR_`.** Before, every function started with lower-case `bdr_`, except `BDR_NN()`. This is a clean rename; the old
  lower-case names are **gone** (no aliases). The exported functions:
  `bdr_loglik` -> `BDR_loglik`, `bdr_ML` -> `BDR_ML`, `bdr_sim` -> `BDR_sim`, `bdr_net2newick` -> `BDR_net2newick`, `bdr_newick2net` -> `BDR_newick2net`,
  `bdr_network_check` -> `BDR_network_check`, `bdr_selftest` -> `BDR_selftest`, `bdr_example_network_fig1_left` -> `BDR_example_network_fig1_left`,
  `bdr_example_network_introgression` -> `BDR_example_network_introgression`, `bdr_nn_features` -> `BDR_nn_features`, `bdr_nn_download_model` -> `BDR_nn_download_model`
  (`BDR_NN()` keeps its name). The 100-odd internal functions and constants that start with `bdr_` (for example `bdr_sim_tes`, `bdr_loglik_net`, `bdr_nn_build_model`, `bdr_nn_posterior`,
  `bdr_dd_types`) are renamed in the same way (`BDR_sim_tes`, ...: replace the prefix `bdr_` by `BDR_`), also in the C++ code. Not renamed: the S3 classes (`bdrnet`, `bdrsim`, `bdr_nn`,
  `bdr_nn_model`; the class `bdr_nn_model` is stored in the trained model files, which therefore keep working), the names of files, and the options (`BDR.model_dir`). The rename changes no result: with the same seeds, the code before and after the rename gives
  identical simulated networks, Newick strings, log-likelihoods, summary numbers, log-densities of the trained networks and posterior draws (compared number by number; the 600 and the 30,000 networks per model
  that the training script simulates were also identical between BDR 1.0.6 and this version), and all tests pass. The posterior draws of `BDR_NN()` differ from those of 1.0.8 for the other reasons in the next two entries. The entries of this file below this one use the names that were valid then. Scripts that call the old names (for example the training and check scripts of the neural network)
  must be changed to the new names; the scripts delivered with this version are.
* **BDR_NN(): the posterior draws are restricted to the region that the prior can reach, so the draws, medians and intervals are always finite numbers.** The check of the two
  trained models on 2 million new networks each found some networks (one of the 50,000 random networks that were kept for the population model, none for the species model; one of the 2,000 networks with the highest loss for the species model; the count over all 2 million is on the cluster) for which an interval end was `Inf` or `0`. They are networks far outside the training
  networks (for example one of the 69 summary numbers is 180 standard deviations from its training mean); for them one member of the ensemble (member 3 in both networks that were examined) gives mixture
  components whose standard deviation is thousands of times too large, so that `exp(z)` overflows. For a model with a lognormal prior a draw is now discarded, and replaced by a
  new draw, if the logarithm of one of its parameters is not finite or is more than 8 prior standard deviations from the centre of the prior (the prior density there is about
  1e-14 of its maximum, so the true posterior has no mass in that region). If the acceptance is so small that this cannot be done in 10 rounds, the rest is filled by repeating
  accepted draws, or, if there are none, by moving draws onto the edge of the region. In addition `exp()` is never applied beyond +-700, so no draw is `Inf` or `0`. A model with the
  old log-uniform prior is not changed (its draws cannot overflow).
* **BDR_NN(): K can no longer be below the number of tips minus 1.** The number of species at the present cannot exceed K by one or more (the rates of speciation and of hybridization are 0
  when the number of species is at least K), and in the 100,000 check networks (50,000 per model) the true K was never below tips - 1. But the trained networks describe the posterior by
  mixtures of normal distributions, which cannot have a sharp edge: on 10,000 check networks per model, 1.7% (species) and 1.6% (population) of the draws of K were below tips - 1 (at least one draw in
  96% and 87% of the networks), the lowest 5% of the posterior of K held too little of the true values (0.037 and 0.032 instead of 0.05 of them fell below the 5% quantile) and the 90% interval of K
  covered 0.911 and 0.911 instead of 0.898 (in the 2-million check 0.911 and 0.913). The edge is smoothed, so mass that belongs just above tips - 1 lies just below it. A draw of K that is less than
  a factor of 2.7 (1 natural-log unit) below tips - 1 is now mirrored in the edge (log K becomes 2 log(tips - 1) - log K); a draw further below is discarded and replaced by a new draw. Result on the
  same 10,000 networks per model: the 90% interval of K covers 0.904 (species) and 0.903 (population), the share below the 5% quantile is 0.044 and 0.041, and the 50% interval changes by at most 0.2 percentage points (0.488 and 0.502 instead of 0.490 and 0.504; the median of K moved by at most 0.013 in log10); the Kolmogorov-Smirnov distance of the ranks of K from uniform is 0.021 (species; before 0.019) and 0.013 (population; before 0.020).
  Simply discarding and redrawing all draws below tips - 1 was tried as well and over-corrects (the share below the 25% quantile of the posterior of K became 0.280 instead of 0.250 for the species model),
  which is why the draws are mirrored. The lower end of the 90% interval of K rises by more than 0.01 (log10) for 11% (species) and 9% (population) of the networks, by 0.0009 at the median, at most 0.07.
  What is left of the over-coverage of K (0.5 to 0.6 percentage points, and more for large networks: 0.919 for 191 to 1000 tips) is a property of the trained networks and can only be removed by training
  (for example with ln(K - (tips - 1)) as the predicted quantity, which has a sharp edge by construction).
* **New element `share_outside` and a new warning.** `BDR_NN()` returns `share_outside`, the share of the first `n_draws` draws that was discarded because they were outside the region that the prior
  can reach (not counting K below tips - 1), and warns when it is above 1%: the ensemble is then unreliable for this network, whatever the intervals look like. In 10,000 random check networks per model
  the share was never above 0.3% (no false warning); for the two networks that had infinite intervals it is 17%.
* **Nothing changes for an ordinary network, except for the lower end of K.** For the six other parameters the draws are those of 1.0.8 for the same seed (the random numbers used are the same) unless
  a draw is outside the region or K is more than a factor of 2.7 below tips - 1. On 10,000 random check networks per model the coverage of the six parameters did not change (the fourth decimal);
  for 88% (species) and 90% (population) of the networks the ranks of the true values were identical, for the others at most 4 of the 1,000 ranks were different.
* **The address of the trained models.** `BDR_nn_download_model()` now fetches `https://raw.githubusercontent.com/rsetienne/BDR/master/models/<file>` and, if the file is not there
  (for example when the models are only on the branch `develop`), `.../develop/models/<file>`. No tag is used. A file is kept only if its md5 checksum is the one stored in the
  package, so a branch that moves cannot give a wrong file. (`https://github.com/rsetienne/BDR/models/<file>` is not a file address on GitHub; the web page of a file is
  `github.com/rsetienne/BDR/blob/<branch>/models/<file>`, the file itself is at `raw.githubusercontent.com`.) The error message lists every address that was tried.
* **Package structure.** The source tree has the folder `models/` (the two trained models, `MD5SUMS`, `README.md`) and `.Rbuildignore` has the line `^models$`, so `R CMD build` leaves the
  models out of the package (the package stays small) while the repository keeps them.
* **Tests**: `test-bdr-nn-draws.R` (a member with a standard deviation of 1500 ln-units: finite draws inside the region, `share_outside` about the share of that member, the warning,
  all members bad, an old-prior model unchanged, exactly the 1.0.8 draws when nothing is outside, K below tips - 1: draws just below the edge mirrored and the others unchanged, draws far below replaced); `test-bdr-nn-download.R` has new tests of the default address and the order
  master then develop (with a simulated fetch, no internet).
* The trained models (`BDR_NN_*_v3.rds`), the likelihood, the simulator, the summary numbers and `BDR_ML()` are unchanged from 1.0.8.

# BDR 1.0.8

* **The trained models are downloaded, not shipped.** The trained models of `BDR_NN()` (5.3 MB each) are not part of the package, so that the package stays small (a package on CRAN
  may not be larger than 5 MB). They are in the folder `models/` of the GitHub repository (`BDR_NN_species_v3.rds`, `BDR_NN_population_v3.rds`); the folder is listed in `.Rbuildignore`, so
  it is not in the package that `R CMD build` makes. The new function `bdr_nn_download_model(dd_type)` copies a model to your computer, once, when you ask for it.
* **Written to follow the CRAN policy.** Nothing is downloaded when the package is installed or loaded, in the examples or in the tests, and `BDR_NN()` never downloads by itself.
  Nothing is written to a folder that you did not choose: the folder is the argument `dest`, or the option `BDR.model_dir`, or, only in an interactive session and after you have
  answered yes, the user data folder of R (`tools::R_user_dir("BDR", "data")`); in a non-interactive session without `dest` and without the option the function stops. The file is
  first saved in a temporary file and compared with the md5 checksum that is stored in the package (a file that differs is not kept); the address must start with `https://` (or be a
  local folder or a `file://` address, for a mirror); the option `timeout` is raised only while the function runs. If there is no connection or the file is not there, the function
  stops with a message that says what to do; `BDR_NN()` without a model gives a message that names the function. The address is a tag of the repository (`models-v3`), which does not move.
* **`BDR_NN(model = NULL)`** now looks for the newest `BDR_NN_<dd_type>_v<n>.rds` in the folder of the option `BDR.model_dir` or else in the user data folder of R (a model in
  `extdata`, as in older versions, is still used first). A model file given with `model =` works as before. `DESCRIPTION` now lists `tools` and `utils` in `Imports` and the repository in `URL`.
* **Tests**: `test-bdr-nn-download.R` (no internet needed): the list of models and its checksums; the choice of the folder (given, option, interactive yes or no, non-interactive stop);
  copy from a local folder and from a `file://` address; a wrong checksum, a missing file and an `http://` address are refused and leave nothing behind; a file that is already there is
  recognised and not replaced without `overwrite = TRUE`; `options(timeout)` is restored; `BDR_NN()` finds a downloaded model by itself and gives a clear message when there is none.
* The model, the likelihood, the simulator, the summary numbers, the posterior and `bdr_ML()` are unchanged from 1.0.7.

# BDR 1.0.7

* **BDR_NN(): no false warning "outside the range of the training networks" for networks with 8 tips.** The limits of the training range are stored in the model
  file as they were read from single-precision training files; the lower limit of `logS`, log(8), is stored as 2.07944154739, which is 5.7e-9 *above* log(8) in double
  precision, and the rule (tolerance 1e-9) flagged every network with exactly 8 tips (about 5% of the training networks have 8 tips). Only the warning was wrong; the
  posterior was not affected. The upper limit (1,000 tips) is stored above log(1000) and was never affected.
* **Counts are compared as whole numbers.** 23 of the 69 summary numbers are the logarithm of a count: `logS` (tips), `ltt1` to `ltt20` (lineages), `n_h` (1 + hybridizations)
  and `n_i` (1 + introgressions). The new internal function `bdr_nn_outside_range()` recovers the count by rounding `exp(x)` (`expm1(x)` for `n_h` and `n_i`) and compares it with
  the whole-number limits recovered from the model file in the same way, so no tolerance is needed and no rounding of a stored limit can matter. The recovery is exact as long
  as the single-precision error of the stored limit is below 0.25 of a count (counts up to several hundred thousand; the limits of the models trained so far are 1,000 to
  240,000); a number with a larger limit is compared like the others. The other 46 numbers (times, branch lengths, fractions, yes/no flags) are real numbers and are compared
  with the stored limits and the tolerance of 1e-9 as before. The warning text is unchanged. Model files do not change: the limits are recovered when `BDR_NN()` is called.
* **Tests**: `test-bdr-nn-range.R`: the 23 count numbers are logarithms of whole numbers; 8 and 1,000 tips are inside the range with single-precision limits (and 7 and 1,001
  outside); for each of the 23 numbers and random limits, the smallest and largest count are inside and one less and one more are outside; a limit too large for single precision
  and the real numbers behave as before; `BDR_NN()` end to end with a network of 8 tips (no range warning) and with a model whose smallest number of tips is 9 (warning for `logS`).
* The model, the likelihood, the simulator, the summary numbers, the posterior and `bdr_ML()` are unchanged from 1.0.6. No trained model is part of the package yet.

# BDR 1.0.6

* **BDR_NN(): models with a lognormal prior.** A model file can now carry its prior (element `prior`, made by `bdr_nn_lognormal_prior()`): every parameter has a
  lognormal prior, so it can take any positive value; the bounds of the old log-uniform prior are the central 95% interval (meanlog = log(sqrt(L U)),
  sdlog = log(U / L) / 3.92). The network then estimates log(parameter) directly (no logit transform, no lower edge of K at the number of tips). `BDR_NN()` returns the
  prior in the element `prior`, warns when most of the posterior sits in the far tails of the prior (instead of at the edges of a range), and `plot()` draws the lognormal
  prior density. Model files without a `prior` field (the models trained with 1.0.5) work exactly as before.
* **bdr_sim_tes(max_species = )** (internal fast path): stops a simulation as soon as more than `max_species` species are alive and returns the status
  `"too many species"`. It is used to skip draws that would give networks far above the window of interest (1,000 tips) early, which matters for the long tail of a lognormal prior on K.
  The default (0) means no limit and the simulation is unchanged (same seed, same network).
* **Tests**: `test-bdr-nn-lognormal.R`: the lognormal prior and its transform, the old transform unchanged, the species cap, `BDR_NN()` with a lognormal model.
* The model, the likelihood, the simulator (apart from the cap) and `bdr_ML()` are unchanged from 1.0.5.

# BDR 1.0.5

* **BDR_NN(): neural posterior estimation** of the parameters from one network, for `dd_type = "species"` and `"population"`. The answer is a posterior
  distribution (draws, median, credible interval, correlations), computed in a fraction of a second whatever the size of the network (8 to 1000 tips).
  The trained network is read from a model file (`model = ` or `extdata/BDR_NN_<dd_type>.rds`) and evaluated in base R: no Python and no extra package is needed
  to *use* it. The parameters are rates per crown age (also returned per unit of your own time) and are named after the model: lambda_0 and lambda_s
  (species model; lambda_0 is the completion rate multiplied by f(N)), lambda and lambda_s0 (population model; lambda_s0 is the subdivision rate multiplied by f(N)),
  mu, mu_s, eta_h, eta_i, K. The prior is log-uniform: K 10 to 1000, first rate 0.1 to 100, second rate 1 to 1000, mu 0.01 to 10, mu_s 0.01 to 100, eta*K 0.001 to 10.
  `print`, `summary` and `plot` methods (marginal posteriors against the prior; pairs plot).
* **bdr_nn_features()**: the 69 summary numbers of a network (base R).
* Internal functions to build the model file from the output of the Python training script (`bdr_nn_build_model()`) and the forward pass of the network.
* **Tests**: `test-bdr-nn.R`: the summary numbers (scale-free, complete), the transformation of the parameters, the base-R forward pass against PyTorch
  (difference below 1e-4 on a toy network shipped in `tests/testthat/nn_toy`), the sampler, and `BDR_NN()` end to end.
* The model, the likelihood, the simulator and `bdr_ML()` are unchanged from 1.0.4.

# BDR 1.0.4

* **The simulator is written in C++** (`src/bdr_sim.cpp`). `bdr_sim()` uses it by default (`engine = "cpp"`); the R version is still there
  (`engine = "R"`) as the reference for the tests. It simulates the same process but does not give the same network for the same seed.
  Measured, per simulated network (same parameters, 2 CPU cores): the internal fast path `bdr_sim_tes()` takes 0.9 to 1.7 ms; the R simulator takes
  4 ms for a network of about 8 tips, 40 to 95 ms for 15 to 40 species and 400 to 650 ms for about 150 species, so the fast path is 5 times
  (smallest networks) to 400 times (largest) faster. `bdr_sim()` itself, which also builds the tables of species, events and reticulations in R,
  is only 1 to 8 times faster than before, because that part is still R code. A network with 900 tips and 800 reticulation nodes takes about 10 ms
  in the fast path. Two lists keep the 0-species and the 1-species, so that picking, adding and removing a species takes constant time.
* **Pruning to the observed network in C++** (`bdr_make_net()`, `engine = "cpp"`), and a vectorized table of the reticulation nodes
  (`bdr_retic_table()`; the loop version is `bdr_retic_table_R()`). The tables are identical to those of the R versions (tested on 1,554 graphs).
* **Internal fast path** `bdr_sim_tes()`: simulates until the clade survives and returns only the network of the sampled extant species and the
  numbers of hybridizations and introgressions in the history (all and visible); no table of species, no log of events, no network of all lineages.
  It has a time limit (seconds). It is meant for simulation-based inference.
* **Tests.** The full test suite of 1.0.3 passes with the C++ simulator. New: `test-simulator-cpp.R` (pruning, tables, reproducibility, the
  fast path, and the numbers of species of the C++ and R simulators against each other and against the chain of the numbers of 0- and 1-species).
* The model, the likelihood and all results of `bdr_loglik()` and `bdr_ML()` are unchanged.

# BDR 1.0.3

* **Change of the model `dd_type = "species"`.** In 1.0.2 the hybridization rate of every pair of species was multiplied by
  `f(N) = max(0, 1 - N/K)` (`N` = number of species). Now only the hybridization that **increases** the number of species depends on `N`:
  the hybridization of two 1-species (type 11), `eta_h_11(N) = eta_h f(N)`. The hybridization of a 0-species with a 1-species (type 01, the
  number of species stays the same) and of two 0-species (type 00, the number of species decreases by one) have the constant rates
  `eta_h_01` and `eta_h_00`. The completion of a speciation is still `lambda(N) = lambda f(N)`; the subdivision rate `lambda_s0`, the loss of a
  subpopulation `mu_s`, the extinction rate `mu` and the three introgression rates are constant, as before. Because only events that
  increase the number of species need `N < K`, the number of species still cannot exceed `K`, and the truncation
  `nmax = ceiling(K) - 1` is still exact.
* **What changed inside.** `bdr_rates_vec()` (R), the right-hand side `bdr_rhs_direct` and the node transition `bdr_event_apply()` (C++).
  The `rhs = "tables"` method uses `bdr_rates_vec()` and so follows the new rule automatically.
* **`dd_type = "population"` is unchanged**: the log-likelihoods and the simulated networks are identical to those of 1.0.1 and 1.0.2.
* **Tests.** `test-species-dd.R`: the test of the rates now expects the new rule (`eh11 = eta_h_11 f`, `eh01` and `eh00` constant); the
  tests against independent chains of the number of species use the same rates function, so they check the new rule too.

# BDR 1.0.2

* **New argument `dd_type`** in `bdr_sim()`, `bdr_loglik()` and `bdr_ML()` (and in the internal `bdr_loglik_net()`): the type of diversity
  dependence. Let `f(N) = max(0, 1 - N/K)`.
  * `dd_type = "population"` (the default; the model of 1.0.0 and 1.0.1): `N` is the number of **subpopulations** of all species
    (a 0-species has one, a 1-species two), and only the subdivision depends on it, `lambda_s(N) = lambda_s0 f(N)`.
  * `dd_type = "species"` (new): `N` is the number of **species** of all species (0-species and 1-species count one each; seen and
    unseen), and only the rates of the events that create a species depend on it: the completion of a speciation,
    `lambda(N) = lambda f(N)`, and the hybridization of a pair of species, `eta_h(N) = eta_h f(N)` (the same factor for the three
    pair types 00, 01 and 11). The subdivision rate `lambda_s0`, the loss of a subpopulation `mu_s`, the extinction rate `mu` and the
    three introgression rates are constant. The number of species cannot exceed `K` (a completion or a hybridization needs `N < K`).
* **What changed inside.** The rates are evaluated with the number that belongs to `dd_type`: the master equation between two nodes
  (`bdr_terms()`), the weight of a hybridization node (`bdr_event()`; `N` is the number of species before the event), the process used
  for the conditioning (`bdr_cond_*()`) and the simulator all use the number of subpopulations (`"population"`) or of species
  (`"species"`) of the state they are in. `bdr_sim()` returns the `dd_type` it used.
* **Nothing changes for `dd_type = "population"`.** The simulated networks (same seed) and the log-likelihoods are identical to those of
  1.0.1 (checked on simulated networks with and without reticulations and with `cond = 0` and `1`).
* **Tests** (`test-species-dd.R`, new): the rates; the two types are the same model without diversity dependence (`K` very large); the
  likelihood of trees against independent chains of the numbers of species (stem with one tip, crown with two tips, crown with three
  tips integrated over the branching time); the simulator against the chain of the numbers of species, including hybridization;
  networks with hybridizations and introgressions: class frequencies of simulations against integrals of the likelihood, and the
  identity `E_theta0[L_theta1 / L_theta0; class] = P_theta1(class)` with different `K` for the two parameter sets; the probability of
  the conditioning event against the fraction of surviving simulations; `bdr_ML(dd_type = "species")`.
* **Cost.** With `dd_type = "species"` and a large `K` the number of unobserved species that has to be tracked (`nmax`) is large when extinction
  is high; the number of species cannot exceed `K` and at least one species of the network is alive at any time, so `nmax = ceiling(K) - 1` is exact (`ceiling(K) - 2` as long as both crown lineages are alive). For networks of about 20 tips the cost of the exact
  likelihood is large (see the notes of the simulation study).

* **New argument `rhs`** in `bdr_loglik()` and `bdr_ML()` (and in the internal `bdr_loglik_net()`): how the right-hand side of the ODE
  between two nodes, and the transition at a node, are computed. `rhs = "tables"` (the default) is the method of 1.0.0 and 1.0.1:
  for every state and every term of the equation it stores the index of the source state and the coefficient. `rhs = "direct"`
  (needs one of the `odeint::` methods) computes both from the state itself and stores nothing per term (C++ class
  `bdr_rhs_direct`, built from small tables per code of the tracked lineages, per composition of the pooled lineages and per pair
  of unobserved species; states with probability zero are skipped). The node transition is also done in C++
  (`bdr_event_apply()`, described for every code of the tracked lineages by `bdr_event_codes()`), so that R holds no vector with one
  element per state. The two options give the same log-likelihood (identical up to the tolerance of the ODE solver; `test-direct-rhs.R`
  compares the right-hand sides, every node of the test networks, the log-likelihoods and the maximum likelihood estimate).
  Measured on networks of 20 tips with `K = 25` and `nmax = 24` (see the notes of the simulation study): one exact likelihood needs 0.3 to 3 GB
  and 1 to 5 minutes with `rhs = "direct"`; for a network with 3125 configurations of the tracked lineages and `nmax = 10` the tables
  needed 4.5 GB where `"direct"` needs 0.13 GB.

# BDR 1.0.1

* **Bug fix: named parameter vectors.** A parameter vector with names, such as
  `c(lambda = 1.5, lambda_s0 = 2.5, mu = 0.2, mu_s = 0.4, eta_h = 0.03, eta_i = 0, K = 12)`, made `bdr_sim()` carry out
  the events wrongly (the event rates carried the names of the parameters, so the event names read by the simulator no
  longer matched), and the simulated networks had one or two tips. The parameter vector is now converted to a plain numeric vector in
  `bdr_pars11()`, which every function uses. The likelihood was not affected. Added a test (`test-parameters.R`).
  No other change: all results of 1.0.0 obtained with unnamed vectors stay valid.

# BDR 1.0.0

**A new model.** Version 1.0.0 implements the model of `main.tex` (Section 3): subdivision, completion of the speciation
(the node of the network is the time of the subdivision), loss of a subpopulation, extinction, and hybridization and
introgression whose rates depend on the types of the two species. It is not a modification of 0.3.3: the parameters, the
events and the observed network are different, and results of earlier versions cannot be compared with it.
From now on, updates change the third digit (1.0.1, 1.0.2, ...) until announced otherwise.

* **The model.** A 0-species has one subpopulation, a 1-species two. A 0-species subdivides at rate `lambda_s0 max(0, 1 - N/K)`,
  where `N` is the number of subpopulations of all species; this is the only rate that depends on diversity. A 1-species
  completes its speciation at rate `lambda` (the two subpopulations become two 0-species that diverged at the time of the
  subdivision), loses one subpopulation at rate `mu_s`, and every species goes extinct at rate `mu`. A hybridization of
  two species leaves one 0-species when both are 0-species; when one is a 1-species, the 0-species disappears and the
  1-species continues as a 0-species; when both are 1-species, both continue as 0-species. In every case a new 0-species
  (the hybrid) is formed (for two 0-species, the hybrid is the one that remains). An introgression only connects two species. The rates
  of hybridization and introgression are per pair of species (not per pair of subpopulations); a 1-species takes part with
  one of its two subpopulations, chosen at random.
* **Parameters.** `pars1` has 7 elements (`lambda, lambda_s0, mu, mu_s, eta_h, eta_i, K`: the three hybridization rates are equal and the
  three introgression rates are equal; for observed networks) or 11 elements (the first seven, with `eta_h` and `eta_i` the rates of
  two 1-species, followed by `eta_h_01, eta_h_00, eta_i_01, eta_i_00`). Removed: `lambda1_0` (parameter 8 of 0.3.3), the diversity dependence of
  the rates other than subdivision, `mu_s0`, `eta_h0`, `eta_i0`. `bdr_ML()` takes ids 1:7 or 1:11 and returns the columns
  `lambda, lambda_s0, mu, mu_s, eta_h, eta_i, K, eta_h_01, eta_h_00, eta_i_01, eta_i_00, loglik, df, conv`.
* **The observed network.** The lineages of the network are lineages of subpopulations. At the present one subpopulation of every
  extant species is sampled (random for a 1-species); a subdivision is a node if both new subpopulations have sampled descendants (node type
  `"subdivision"`, formerly `"speciation"`); a hybridization is a node with two parents of **positive** branch length and one child; an
  introgression is two attachment nodes joined by branches of length **zero** to a node without child. There are no ghost parents anymore:
  **a branch of length zero into a hybridization node is refused** by `bdr_network_check()` (it was the way to write a parent that continues in
  versions 0.2.9 to 0.3.3). In version 1.0.0 a parent that continues has a subdivision node.
* **The likelihood** is exact and follows the types of the lineages that still have a node ahead (single lineages, and pairs of lineages that came from one
  subdivision and may still be one 1-species), the other lineages as aggregates, and the numbers of unobserved 0- and 1-species (up to `nmax`) at
  the same time. It is the density of one labeled configuration of the network (the crown lineages are labeled, as in DDD).
  `max_tracked` (element 7 of `pars2`, default 10) is the base-2 logarithm of the largest number of configurations of tracked lineages.
  **`lineage_types = "pooled"` is not available in 1.0.0** (it was an approximation of earlier versions).
* **Conditioning** (`cond = 1, 2`) is computed for the process of numbers of species by class (0-species and 1-species with and without ancestry from a crown lineage); a hybrid descends from both
  of its parents; an introgression gives no descendants. `cond = 3` is not implemented.
* **Files.** New: `R/bdr_state.R`, `R/bdr_terms.R`, `R/bdr_events.R` (state space, master equation between nodes, node transitions). Rewritten: `R/bdr_utils.R`, `R/bdr_loglik_net.R`,
  `R/bdr_sim.R`, `R/bdr_cond.R`, and the reader, writer, plot, example and ML files. The C++ code is unchanged.
* **Published networks.** Of the six networks in `inst/extdata/networks`, four (spruce, yeast, two Panthera) are valid in 1.0.0. The Melampodium and
  bread wheat networks use the old convention (zero-length branches into the hybrid nodes: both parents continue) and are refused until subdivision times are
  supplied for the continuing parents; the files and `networks_summary.csv` say so.
* **Tests** (all new, `tests/testthat`): parameters and rates; state indexing; the likelihood of a stem, a crown and a three-tip tree against an independent chain of the numbers of 0- and 1-species;
  the DDD limit (`lambda -> Inf`, `mu_s = 0`, no reticulations; own reference and, if installed, `DDD::dd_loglik`); exact formulas for hybridization and introgression without subdivisions;
  rates equal to zero; the odeint, lsoda and matrix-exponential solvers; class frequencies of simulated networks against integrals of the likelihood; the identity
  `E_theta0[L_theta1 / L_theta0; class] = P_theta1(class)` for networks with several reticulations; conditioning probabilities against closed forms and simulations;
  the simulator; the reader and writer; `bdr_ML()`.

# BDR 0.3.3

* **A 1-species can speciate at a different rate than a 0-species (new parameter 8, `lambda1_0`).** Before, every species
  speciated at rate `lambda0 (1 - N / K)`, whether or not it had a subpopulation. Now a 0-species speciates at
  `lambda0 (1 - N / K)` and a 1-species (a species with a subpopulation) at `lambda1_0 (1 - N / K)`; after a speciation
  the parent is a 0-species and the daughter (the former subpopulation) is a 0-species, as before. The parameter is optional:
  with 7 parameters, `lambda1_0 = lambda0`, and every result is the same as in 0.3.2 (checked: identical simulated
  networks for the same seed, likelihoods equal to 1e-13). It works in `bdr_loglik()`, `bdr_loglik_net()`, the
  conditioning (`cond = 1, 2`), `bdr_sim()` and `bdr_ML()` (parameter id 8; the result has a new column `lambda1_0`
  after `K`; with the 7 original ids `lambda1_0` is set equal to `lambda0`).
* **Reduced models.** (1) With `lambda1_0 = lambda0` and `eta_h0 = eta_i0 = 0` the types of the lineages do not matter and
  the likelihood is the DDD likelihood (`ddmodel = 1.3`, `cond = 0`, `btorph = 1`, `soc = 2`, K = K'), for any
  `lambda_s0` and `mu_s0`. (2) With `lambda0 = 0` only a 1-species can speciate: a species must first be
  subdivided, and the node of the network is the moment at which the subpopulation becomes a species. **This is not
  the protracted birth-death model of the PBD package** (there an incipient species is a lineage of its own, the node is
  the initiation of speciation, several incipient lineages of one species can coexist, and they survive the extinction
  of the parent); the two models share only the plain birth-death limit. (3) With `lambda0 = 0` and `lambda_s0`,
  `mu_s0` very large the model becomes a birth-death model with speciation rate `lambda1_0 lambda_s0 / (lambda_s0 + mu_s0)`.
* **Consequence for the cost.** When the speciation rates differ, the types of the lineages matter at every speciation
  node, also without reticulations, so `lambda_s0` and `mu_s0` now enter the likelihood of a tree, and the exact
  likelihood tracks the types of all lineages that still have a node ahead (cost 2^m, as with reticulations;
  `max_tracked`, default 10, so about 20 tips at most). The smaller state space of the conditioning when
  `eta_h0 = eta_i0 = 0` is used only when `lambda1_0 = lambda0`. **`lineage_types = "pooled"` is a poor approximation when the rates differ** (in test trees of
  5 to 8 tips with `lambda0 = 0` it was off by 0.3 to 1.2 in the log-likelihood); use it only with equal rates, or with
  at most two lineages alive at the nodes, where it is exact.
* Tests (new file `tests/testthat/test-speciation-types.R`): equality of the 7- and 8-parameter calls; DDD (own reference
  and, when `DDD::dd_loglik` is available, DDD itself); an independent state-dependent branching calculation (ClaSSE-type,
  written without package code) for different speciation rates, `lambda0 = 0` included, with and without a carrying
  capacity; the likelihood with the types of all lineages for networks with reticulations; simulations against the
  conditioning probabilities and an end-to-end check for `lambda0 = 0`; the fast-switching limit; `bdr_ML()` with parameter 8.
  The existing test of the column names of `bdr_ML()` was changed (new column `lambda1_0`).

# BDR 0.3.2

* `R CMD check --as-cran` no longer gives the NOTE "Found the following calls to attach()" for `R/bdr_sim.R`.
  The simulator `bdr_sim()` had an internal helper function called `attach()` that adds an attachment node to the
  lineage of a host. It was not R's `attach()` (it does not change the search path), but the check cannot tell the
  difference. The helper is now called `add_attachment()`. Nothing else changes: with the same seed `bdr_sim()`
  gives the same networks, and the likelihood functions are not touched. The code is otherwise that of 0.3.1.

# BDR 0.3.1

* **Missing species can have a subpopulation (`missnumspec`).** With `missnumspec > 0` the likelihood
  now counts every final state in which the number of unobserved species that are alive at the present
  equals `missnumspec`, whether these species are 0-species or 1-species. Before (up to 0.2.9) only the states
  in which all missing species were 0-species, and none had a subpopulation, were counted. The observed
  species were already summed over both types, and the conditioning with `cond = 2` already counted the
  total number of species of both types, so the old rule treated the missing species differently from
  all other species without a reason that follows from the model: sampling a species does not depend on
  whether it has a subpopulation. The old rule left out the probability of every history in which a missing
  species has a subpopulation at the present. The likelihoods with `missnumspec > 0` therefore increase
  (the more so with a large subdivision rate relative to the loss of subpopulations, `lambda_s / mu_s`);
  likelihoods with `missnumspec = 0` do not change. Tests: without reticulations (`eta_h = eta_i = 0`) the
  types cannot matter, so the likelihood with `missnumspec > 0` must not depend on `lambda_s` and
  `mu_s` (it did before); and the new states add to the old ones.
* Version 0.3.1 also contains everything of 0.2.9 (below), which was never released. The working copy of this version carried the number 0.3.0 while the published networks were fitted; 0.3.1 is the same code with the version number raised (the third digit is raised for every new tarball).

# BDR 0.2.9

* **Model: subdivisions are not seen in a reconstructed network, and the likelihood integrates over the unobserved
  waiting time between a subdivision and a reticulation.** Before, a hybridization or an introgression had to
  find its two parents as visible subdivisions (or as ghost parents), so the network claimed to know that the
  subpopulation was formed at the moment of the reticulation. A zero waiting time gave a likelihood that kept
  rising with the reticulation rate (the "lead" that the networks of version 0.2.8 needed was a workaround for
  this). Now a reticulation sits at its own age on the lineages of the species that take part in it. The
  likelihood only requires that these species are 1-species (have a subpopulation) at that age, whatever
  the time since they were subdivided. That time is integrated out by following the types (0-species or
  1-species) of the lineages through the master equation. Long waiting times are therefore possible, they
  need a small subdivision rate or a small reticulation rate, and they also carry information on the
  subdivision rate through the hybridizations that did happen. When only introgressions are visible,
  the subdivision rates and the introgression rate enter largely as a product, so they are hard to estimate
  separately (hybridizations, which create species, are expected to be more informative).
* **Convention for networks.** A species that continues after a reticulation has a node of the new type
  `"attachment"` on its lineage at the age of the reticulation, with a branch of **length zero** to the
  reticulation node; an attachment node is not an event. A species that has no extant descendants after a
  hybridization (a ghost parent) has a branch of positive length into the hybridization node. An introgression
  has two attachments and leaves no trace if one of its partners has no extant descendants, so both branches
  into an introgression node must have length zero (a positive length gives an error that says so). The node
  type `"subdivision"` no longer exists. In Extended Newick: `((A:2,(H:2)#H1:0):3,(B:2,#H1:0):3);` is a
  hybridization of two lineages that continue, `((A:2,(i1:0)#LGT1:0):3,(B:2,#LGT1:0):3);` an introgression.
  `bdr_newick2net()` and `bdr_net2newick()` use this convention. **Breaking change:** networks with positive
  branch lengths into an introgression node (for example the `inst/extdata` networks of version 0.2.8, which
  had a lead) are no longer valid. The simulator `bdr_sim()` writes attachment nodes and does not record
  subdivisions in `tes` and `tas`.
* **Exact treatment of the types of the lineages (new argument `lineage_types`).** The default `"exact"` keeps track of
  the type of every lineage that is later involved in a node of the network (a speciation or a reticulation),
  and treats the lineages that end in a tip, which are exchangeable, as a pool. The cost grows as 2^m
  with the number m of tracked lineages that are alive at the same time; the argument `max_tracked` of
  `bdr_ML()` (the 7th element of `pars2` in `bdr_loglik()`, default 10) stops the computation with an
  error message beyond that. `lineage_types = "pooled"` treats all lineages as exchangeable (only the numbers of
  0-species and 1-species are followed): it is exact when at most two lineages are alive at the nodes
  of the network and an approximation otherwise. **The likelihood of version 0.2.8 and earlier is this pooled
  one; it was not exact for networks with three or more lineages** (log-likelihood differences of 0.1 to 1.9 in
  test networks), because lineages with different histories are not exchangeable. The exact likelihood
  agrees to 1e-9 with a brute-force computation that follows the type of every lineage, and the
  integrals of the likelihood over the node times agree with the frequencies of the network classes in
  simulations (hybridizations and introgressions, with and without ghost parents, two and three lineages).
* The ODE system gets states (types of the tracked lineages, number of 0-species among the pooled lineages,
  unobserved 0- and 1-species); the interface to the C++ solver is unchanged. The internal functions
  `bdr_state_table()`, `bdr_idx()`, `bdr_terms()`, `bdr_generator()` and `bdr_rhs_setup()` take the numbers of
  tracked and pooled lineages `(m, p)`. Removed: the hypotheses about visible subdivisions, their merging and
  the lookahead pruning of 0.2.5, which are no longer needed.
* `bdr_example_network_fig1_left(t_root, t_hyb)` and `bdr_example_network_introgression(t_root, t_intro)`: the
  arguments `t_sub1` and `t_sub2` are removed (there are no visible subdivisions). `plot()` draws an attachment
  node on its lineage, so the lineage stays straight and the branch of length zero is a vertical line.
* The tests are rewritten for the new model: exact densities of two-lineage networks, the likelihood with the
  types of all lineages (brute force), the types of the lineages (exact versus pooled), network classes versus
  simulations, structure of simulated networks, and reading and writing of the new convention.
* Fix in `bdr_newick2net()`: branch lengths written with a limited number of digits could leave a tiny positive
  length where a branch of length zero was written, which changed the interpretation of the network; the
  ages of the two ends of such a branch are now made equal.

# BDR 0.2.8

* Fix: `NAMESPACE` now loads the compiled code with `useDynLib(BDR, .registration = TRUE)` and imports
  `Rcpp::sourceCpp()` (the two roxygen tags are in the new file `R/BDR-package.R`). The functions in
  `R/RcppExports.R` call the compiled routines by their registered names, for example
  ``.Call(`_BDR_bdr_integrate_odeint`, ...)``, and without the registration these names do not exist in the
  package namespace. The default method `"odeint::runge_kutta_fehlberg78"` of `bdr_loglik()` and `bdr_ML()`
  (and the other odeint methods) then stopped with the error "object '_BDR_bdr_integrate_odeint' not found",
  and 39 tests failed in the GitHub Actions check. The methods `"lsoda"` and `"analytical"` were not affected.
* `.Rbuildignore` excludes the directory `.github`, which `R CMD check` reported as a hidden directory.
* New function `bdr_newick2net()` reads a network in Extended Newick format, the format written by
  `bdr_net2newick()`, into a `bdrnet` object that `bdr_loglik()` and `bdr_ML()` take. Branch lengths are
  times; `#H<k>` marks a hybridization and `#LGT<k>` an introgression (with the zero-length dummy leaf
  that `bdr_net2newick()` writes, which is removed). The two paths from the root to a reticulation node must
  have the same length, otherwise the network is not time-scaled and an error is given. A network that is
  written and read back has the same likelihood, which is tested.
* Six published time-scaled networks with reticulations (three hybridization networks of plants, one
  introgression network of yeast and two of the genus *Panthera*) are installed as Extended Newick files in
  `inst/extdata/networks/`, together with the table `networks_summary.csv` that gives the reference, the time
  unit and the caveats of each. The tests read them and compute their likelihoods.

# BDR 0.2.7

* Documentation: American spelling throughout the package (for example "optimize", "optimization",
  "color", "labeled", "behavior"), including the messages printed by `bdr_ML()`, and one space between
  sentences in the roxygen documentation, the help pages and `DESCRIPTION`. No change in functionality.

# BDR 0.2.6

* `src/odeint_helper.h` includes only the parts of Boost.odeint that are used (four steppers,
  `make_controlled`, `integrate_adaptive`) instead of `<boost/numeric/odeint.hpp>`: about 30% faster
  compilation. Boost.uBLAS and Boost.Serialization are still included by odeint itself
  (`algebra_dispatcher.hpp`), so their compiler warnings with `-Wall -pedantic` (as used by
  `devtools::load_all`) remain; they come from the Boost headers, are harmless, and also occur for DDD.
* Checked builds: GCC 13 and GCC 14 (Linux, `-O2` and the debug flags of `devtools::load_all`:
  `-UNDEBUG -Wall -pedantic -g -O0 -gdwarf-2`), and a Windows object built with the MinGW-w64 cross-compiler
  with the same debug flags against Boost 1.87 (6,313 sections, far below the limit of 32,767 of the Windows
  object format).

# BDR 0.2.5

* The likelihood sums over the interpretations of the nodes of the network (speciation or subdivision at a
  branching node; hybridization or introgression with visible or ghost parents). The number of
  interpretations carried grew exponentially with the number of reticulations that are open at the same time.
  A lookahead now removes interpretations that would die later anyway (`bdr_net_prepare()`, exact: the
  likelihood does not change, which is tested):
  1. a child branch that enters an introgression node must be the subpopulation branch (both parents of an
     introgression must be visible subdivisions): no speciation reading, and only that child can be the
     subpopulation branch (if both children enter introgression nodes the network is impossible);
  2. the host lineage cannot reach another node before the subpopulation branch has been used (a forced
     lineage cannot branch and a pending subpopulation cannot be a ghost parent), so a subdivision
     reading is dropped if the next node of the host is older than the node where the subpopulation
     branch ends, or is that node;
  3. an introgression with a parent that is not a branching node has likelihood 0 at once.
* Measured gain (largest number of interpretations; time, nmax = 10, default solver, before -> after):
  mixed networks 20 tips / 4 reticulations: 16 -> 4, 0.17 -> 0.08 s; 31 tips / 8: 128 -> 16, 1.3 -> 0.37 s;
  45 tips / 11: 512 -> 16, 6.4 -> 0.68 s; 43 tips / 13: 256 -> 16, 5.9 -> 0.43 s;
  69 tips / 20: > 8192 -> 16, > 100 s -> 2.0 s; 96 tips / 25: > 4096 -> 512, > 100 s -> 14 s;
  an 82-tip network with 20 reticulations (killed because of memory before): 5.2 s (nmax 10), 14.6 s (nmax 20).
  Networks with introgressions only: always a single interpretation (32 -> 1, 128 -> 1; 0.47 -> 0.09 s,
  1.3 -> 0.12 s). Networks with hybridizations only: no gain (32 -> 32, 256 -> 256), because the speciation and
  the subdivision reading of a node whose child enters a hybridization node are both possible until the
  hybridization node.
* Internal: `.bdr_stats$max_interpretations` holds the largest number of interpretations of the last
  likelihood evaluation (a diagnostic of the cost); `bdr_loglik_net(prune = FALSE)` switches the lookahead off.

# BDR 0.2.4

* Conditioning (`cond = 1`, 2): the truncation of the conditioning process is no longer silent. In versions
  0.2.2 and 0.2.3 the largest number of species of that process was `nmax + S + missnumspec` and the
  result was returned even if the probability mass that left the truncation was large (for example 4% for
  `K = 100` with 7 tips and `nmax = 20`, which made the log-likelihood about 0.012 too low). Now a warning of
  class `bdr_cond_truncation` is given whenever the limit is reached with a lost mass above 1e-6; it states the lost
  mass and a bound for the error of the probability of the conditioning event.
* The conditioning has its own limit: `nmax_cond` (`pars2[6]` of `bdr_loglik()`, argument of `bdr_ML()`).
  The default is the same as `nmax`, so the default behavior is unchanged apart from the warning.
  The cost of the conditioning grows steeply with `nmax_cond` (the number of states is of the order of the
  fourth power of the largest number of species; for example 1 s for 27 species, 6 s for 34 and 24 s for 42).
* `bdr_ML()` collects the warnings of its many likelihood evaluations and reports them once at the end
  (it also checks the truncation at the estimate itself).

# BDR 0.2.3

* The ODE system is now also solved in C++ with Rcpp and the steppers of Boost.odeint, as in DDD
  (`src/bdr_odeint.cpp`, with `config.h` and `odeint_helper.h` taken from DDD). The right-hand side is the
  shift-and-gather form of 0.2.1, in C++: one functor, `bdr_rhs`, for the likelihood and for the
  conditioning process; the vectors `dg`, `S` and `C` that define it are built in R
  (`bdr_rhs_setup()`, `bdr_cond_rhs_setup()`), terms with a zero coefficient are dropped, and the
  functor is created once and reused for all segments of a likelihood (an external pointer).
* New values of `methode` (as in DDD): `"odeint::runge_kutta_fehlberg78"` (the new default, DDD's default),
  `"odeint::runge_kutta_cash_karp54"`, `"odeint::runge_kutta_dopri5"` and `"odeint::bulirsch_stoer"`.
  `"lsoda"` and `"analytical"` remain. All methods give the same likelihood (about 1e-10).
* Speed: 6 to 10 times faster than lsoda for the likelihood (for example 0.08 s instead of 0.78 s for 13 tips
  and `nmax = 14`), and up to 15 times faster for the probability of the conditioning event (0.8 s
  instead of 12 s for a crown with 13 tips and `K = 40`).
* Requirements: a C++ compiler and the package BH (`LinkingTo: Rcpp, BH`).
* New tests: the C++ right-hand side against the R one and against the generator matrix, the integrator
  against exact solutions, every stepper against the matrix exponential, conditioning with every stepper,
  and the errors reported from C++ to R.

# BDR 0.2.2

* Conditioning is implemented, with the options of DDD (`pars2[2]` of `bdr_loglik()`, `cond` of `bdr_ML()`):
  `cond = 0` (crown or stem age only, as before), `cond = 1` (also non-extinction: for a crown both
  crown lineages have extant descendants, for a stem the clade survives) and `cond = 2` (also the total
  number of extant species, `S + missnumspec`). `cond = 3` of DDD is not implemented.
  The likelihood is divided by the probability of the conditioning event. The shortcut of DDD does not
  apply here (species differ in having a subpopulation and a hybrid descends from both crown lineages), so
  the probability is computed from the forward equation of the unconditioned process with four classes of
  species (0- or 1-species, with or without ancestry in crown lineage A), again with a gather-style
  right-hand side. The state space is restricted to the populated classes where that is exact (a stem;
  a crown without reticulations or without subdivision), and the largest number of species grows until
  the probability mass that leaves the truncation is below 1e-6.
* Checked against: the formula of DDD when there are no reticulations (agreement 1e-11), simulations of
  the probabilities of survival and of survival with N extant species (crown and stem, with
  hybridization and introgression), and conditioned simulations (`bdr_sim`) end to end.
* Cost: about 0.05 s for a crown without reticulations, 0.2 s for a stem, 2.5 s for a crown with
  reticulations and 7 tips (`K = 20`), 11 s with 13 tips (`K = 40`), per likelihood evaluation.

# BDR 0.2.1

* The dynamics between two nodes are now computed as in `DDD::dd_loglik_rhs`: the right-hand side of
  the ODE uses shifted copies of a zero-padded state vector (`bdr_rhs_setup()`), with no matrix, and is
  solved with `deSolve::ode` (`methode = "lsoda"`, the new default). The matrix-exponential version of
  0.2.0 is still available as `methode = "analytical"` and serves as a reference; both give the same
  likelihood (differences of about 1e-11). The new method is much faster: for a network with 9 tips and
  `nmax = 10` 0.1 s instead of 16 s, and the optimizer example of the tests 1.5 s instead of 77 s.
* `tolint` of `bdr_ML()` (and `pars2[4:5]` of `bdr_loglik()`) are again used: the tolerances of the solver.
* New tests compare the right-hand side with the generator matrix and the two methods with each other.

# BDR 0.2.0

## Model change
* Introgression (lateral gene transfer) now acts on a pair of 1-species, exactly like
  hybridization, but without creating a third species. The two subpopulations exchange genes
  in both directions and are used up: both species become 0-species. An introgression has no
  direction. The rate `eta_i0` is per pair of 1-species and does not depend on diversity.
  (Before: the subpopulation of one 1-species was transferred into any other species, with a donor
  and a recipient.)
* In the network, an introgression is a node with two parents and no child. It is visible only
  if both parent lineages have extant descendants.
* The coefficients of the hidden hybridization terms (an observed 1-lineage with an unobserved
  1-species, and two observed 1-lineages) are 1, not the factors 2 and 3 of the first draft of
  main.tex (checked against simulations).

## Interface
* `bdr_loglik()` and `bdr_ML()` take a network of class `bdrnet` (for example `sim$tes`) and sum
  over the interpretations of its nodes. The older event-table input and its likelihood were removed.
* `bdr_sim()` simulates the model (output as in `dd_sim`: `tes`, `tas`, `L`, `brts`, plus `events`,
  `reticulations`, `rts` and Extended Newick strings), `plot()` draws the networks, and
  `bdr_net2newick()` writes Extended Newick (`#H` hybridization, `#LGT` introgression written as
  `(i1:0)#LGT1`; the zero-length leaf marks the event and is not a species).
* New examples: `bdr_example_network_introgression()`; `bdr_example_network_fig1_left()` now returns
  a network. `bdr_example_network_fig1_right()` was removed.

## Tests
* testthat tests compare the likelihood with DDD, with exact densities and with simulations.

