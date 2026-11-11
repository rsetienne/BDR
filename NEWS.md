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
