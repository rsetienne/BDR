# One simulation task of the BDR_NN training run, VERSION 4: the lognormal prior of prior_def.R and, new in version 4, MISSING SPECIES.
#   Rscript sim_task.R <species|population> <number of accepted networks> <first seed> <output .rds> [number of seeds of this task]
# One example (one seed):
#   1. draw the 7 parameters from the lognormal prior (eta_tilde = eta * K), as in version 3;
#   2. draw the sampling fraction f of the example: f = 1 with probability P_COMPLETE, otherwise uniform between F_MIN and 1 (prior_def.R);
#   3. simulate with the C++ fast path (crown age 1) until both crown lineages have at least one SAMPLED species; every extant species is in the
#      sample with probability f, independently of the others (BDR_sim_tes(..., sampling_fraction = f), BDR 1.0.17 or later); a simulation that has more
#      than MAX_SPECIES species alive at some moment is stopped at once (counted as "too many species");
#   4. keep the network if it has MIN_TIPS to MAX_TIPS tips (sampled species);
#   5. compute the 69 summary numbers of the network of the sampled species, and the 70th input log(all extant species / sampled species)
#      = log((S + missnumspec) / S), which is 0 when no species is missing.  A user knows it from the number of missing species.
# The seed of every draw is stored: set.seed(seed), the prior draw, the draw of f and the simulation regenerate the network exactly.
# The task stops with an error if it would need more seeds than its range (the 5th argument), so that two tasks can never use the same seed.
suppressMessages(library(BDR))
a <- commandArgs(TRUE); dd <- a[1]; nacc <- as.integer(a[2]); seed0 <- as.integer(a[3]); outfile <- a[4]; nseeds <- if (length(a) > 4) as.numeric(a[5]) else Inf
source("prior_def.R")                                         # nn_sim.sh runs this from the folder with the scripts
if (package_version(as.character(utils::packageVersion("BDR"))) < "1.0.19") stop("BDR 1.0.19 or later is needed (the argument sampling_fraction of the simulator since 1.0.17; since 1.0.19 the summary numbers of networks with very many hybridizations take seconds instead of days)")
prior_draw <- function() { x <- exp(stats::rnorm(7, prior_meanlog, prior_sdlog)); names(x) <- prior_par; x }
fraction_draw <- function() if (stats::runif(1) < P_COMPLETE) 1 else stats::runif(1, F_MIN, 1)
pars_of <- function(p) { x <- c(p[1:4], p[5] / p[7], p[6] / p[7], p[7]); names(x) <- NULL; x }
meta_cols <- c("seed", "fraction", prior_par, "tips", "extant", "nh", "nhv", "ni", "niv", "nret")          # 16 columns: what merge_stream.R keeps as meta data
M <- matrix(NA_real_, nacc, length(meta_cols) + 70); i <- 0; k <- 0; nsmall <- 0; nlarge <- 0; nmany <- 0; nfail <- 0; ntime <- 0; fails <- list(); t00 <- Sys.time()
colnames(M) <- c(meta_cols, BDR:::BDR_nn_feature_names(), "log_missing_ratio")
while (k < nacc) {
  i <- i + 1; if (i > nseeds) stop("task needs more than its ", nseeds, " seeds (from ", seed0 + 1, "): enlarge SEEDS_PER_TASK in config.sh")
  seed <- seed0 + i; set.seed(seed); p <- prior_draw(); f <- fraction_draw()
  s <- BDR:::BDR_sim_tes(pars_of(p), age = 1, soc = 2, dd_type = dd, maxtries = 1e5, time_limit = 60, max_species = MAX_SPECIES, sampling_fraction = f)
  if (s$status != "ok") {
    if (s$status == "too many species") { nmany <- nmany + 1; next }
    if (s$status == "time limit") ntime <- ntime + 1 else nfail <- nfail + 1
    fails[[length(fails) + 1]] <- c(seed = seed, p, fraction = f, tries = s$tries, status = match(s$status, c("ok", "no surviving clade", "time limit"))); next }
  if (s$n_sampled < MIN_TIPS) { nsmall <- nsmall + 1; next }
  if (s$n_sampled > MAX_TIPS) { nlarge <- nlarge + 1; next }
  ft <- BDR_nn_features(s$tes)
  if (any(!is.finite(ft))) stop("non-finite feature at seed ", seed)
  if (nrow(s$tes$nodes[s$tes$nodes$type == "tip", , drop = FALSE]) != s$n_sampled) stop("the number of tips differs from n_sampled at seed ", seed)
  k <- k + 1
  M[k, ] <- c(seed, f, p, s$n_sampled, s$n_extant, s$n_hyb_history, s$n_hyb_visible, s$n_intro_history, s$n_intro_visible, nrow(s$tes$reticulations), ft, log(s$n_extant / s$n_sampled))
  if (k %% 10000 == 0) cat(dd, k, "accepted,", round(as.numeric(difftime(Sys.time(), t00, units = "mins")), 1), "min\n", file = stderr())
}
res <- list(dd = dd, M = M, draws = i, nsmall = nsmall, nlarge = nlarge, nmany = nmany, nfail = nfail, ntime = ntime, fails = if (length(fails)) do.call(rbind, fails) else NULL,
            secs = as.numeric(difftime(Sys.time(), t00, units = "secs")), seed0 = seed0, version = 4L, bdr = as.character(utils::packageVersion("BDR")),
            sampling = c(P_COMPLETE = P_COMPLETE, F_MIN = F_MIN))
saveRDS(res, outfile)
cat(dd, ": accepted", nacc, " draws", i, " too small (< ", MIN_TIPS, " sampled tips) ", nsmall, " too large (> ", MAX_TIPS, " tips) ", nlarge, " stopped at ", MAX_SPECIES, " species ", nmany,
    " no survival", nfail, " time limit", ntime, " seconds", res$secs, "; complete (no species missing) ", sum(M[, "extant"] == M[, "tips"]), " of ", nacc, "\n", sep = " ")
