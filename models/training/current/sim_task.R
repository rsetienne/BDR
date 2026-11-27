# One simulation task of the BDR_NN training run with the LOGNORMAL prior (prior_def.R).
#   Rscript sim_task.R <species|population> <number of accepted networks> <first seed> <output .rds>
# One example: draw the 7 parameters from the lognormal prior (eta_tilde = eta * K), simulate with the C++ fast path until both crown lineages
# survive (crown age 1), keep the network if it has MIN_TIPS to MAX_TIPS tips, compute the 69 numbers.  A simulation that has more than MAX_SPECIES
# species alive at some moment is stopped at once (the draw is counted as "too many species": the network would be far above MAX_TIPS tips).
# The seed of every draw is stored: set.seed(seed) followed by prior_draw() and the simulation regenerates the network exactly.
suppressMessages(library(BDR))
a <- commandArgs(TRUE); dd <- a[1]; nacc <- as.integer(a[2]); seed0 <- as.integer(a[3]); outfile <- a[4]
source("prior_def.R")                                         # nn_sim.sh runs this from the folder with the scripts
prior_draw <- function() { x <- exp(stats::rnorm(7, prior_meanlog, prior_sdlog)); names(x) <- prior_par; x }
pars_of <- function(p) { x <- c(p[1:4], p[5] / p[7], p[6] / p[7], p[7]); names(x) <- NULL; x }
M <- matrix(NA_real_, nacc, 7 + 7 + 69); i <- 0; k <- 0; nsmall <- 0; nlarge <- 0; nmany <- 0; nfail <- 0; ntime <- 0; fails <- list(); t00 <- Sys.time()
colnames(M) <- c("seed", prior_par, "tips", "nh", "nhv", "ni", "niv", "nret", BDR:::BDR_nn_feature_names())
while (k < nacc) {
  i <- i + 1; seed <- seed0 + i; set.seed(seed); p <- prior_draw()
  s <- BDR:::BDR_sim_tes(pars_of(p), age = 1, soc = 2, dd_type = dd, maxtries = 1e5, time_limit = 60, max_species = MAX_SPECIES)
  if (s$status != "ok") {
    if (s$status == "too many species") { nmany <- nmany + 1; next }
    if (s$status == "time limit") ntime <- ntime + 1 else nfail <- nfail + 1
    fails[[length(fails) + 1]] <- c(seed = seed, p, tries = s$tries, status = match(s$status, c("ok", "no surviving clade", "time limit"))); next }
  if (s$n_extant < MIN_TIPS) { nsmall <- nsmall + 1; next }
  if (s$n_extant > MAX_TIPS) { nlarge <- nlarge + 1; next }
  f <- BDR_nn_features(s$tes)
  if (any(!is.finite(f))) stop("non-finite feature at seed ", seed)
  k <- k + 1
  M[k, ] <- c(seed, p, s$n_extant, s$n_hyb_history, s$n_hyb_visible, s$n_intro_history, s$n_intro_visible, nrow(s$tes$reticulations), f)
  if (k %% 10000 == 0) cat(dd, k, "accepted,", round(as.numeric(difftime(Sys.time(), t00, units = "mins")), 1), "min\n", file = stderr())
}
res <- list(dd = dd, M = M, draws = i, nsmall = nsmall, nlarge = nlarge, nmany = nmany, nfail = nfail, ntime = ntime, fails = if (length(fails)) do.call(rbind, fails) else NULL,
            secs = as.numeric(difftime(Sys.time(), t00, units = "secs")), seed0 = seed0)
saveRDS(res, outfile)
cat(dd, ": accepted", nacc, " draws", i, " too small", nsmall, " too large (> ", MAX_TIPS, " tips) ", nlarge, " stopped at ", MAX_SPECIES, " species ", nmany,
    " no survival", nfail, " time limit", ntime, " seconds", res$secs, "\n", sep = " ")
