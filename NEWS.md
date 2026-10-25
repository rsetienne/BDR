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
