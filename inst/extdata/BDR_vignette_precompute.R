# BDR_vignette_precompute.R
#
# Makes the file BDR_vignette_results.rds that the vignette "BDR-introduction" reads.
# The vignette would take too long to build (and needs the trained neural networks, which are not in the package) if it
# did these computations itself: the maximum likelihood fit takes about 10 minutes, the slices of the likelihood a few minutes.
# (These are the times of version 1.0.10, which made the file.  Since version 1.0.16 the likelihood is many times faster; the times
# and the maximum likelihood searches in the file were made again with BDR_vignette_refresh_times.R.)
# Everything here is made by the functions of the package, with the seeds given below, so the file can be made again:
#
#   Rscript BDR_vignette_precompute.R <folder with BDR_NN_NSF_species_v2.rds> <output file>
#
# (the model file is the one of BDR_nn_download_model("NSF_species"); the output file is BDR_vignette_results.rds).
# The file in the package was first made with the GM version 3 model (BDR_NN_species_v3.rds), which is no longer distributed (BDR 1.1.1);
# its neural network results were made again with the NSF version 2 models by BDR_vignette_refresh_nn.R (BDR 1.0.31). To make the whole
# file again: this script, BDR_vignette_precompute_population.R, BDR_vignette_refresh_times.R, then BDR_vignette_refresh_nn.R.
args <- commandArgs(trailingOnly = TRUE)
model_file <- file.path(args[1], "BDR_NN_NSF_species_v2.rds")
out_file   <- if (length(args) >= 2) args[2] else "BDR_vignette_results.rds"
suppressPackageStartupMessages(library(BDR))
stopifnot(file.exists(model_file))
tips_of <- function(net) sum(net$nodes$type == "tip")

res <- list(info = list(BDR_version = as.character(packageVersion("BDR")), R_version = R.version.string, date = as.character(Sys.Date()),
                        model_file = basename(model_file)))

# ---- 1. the example network of the vignette (9 tips, species model) ---------------------------------------------------------------------
pars1 <- c(lambda = 1.0, lambda_s0 = 5, mu = 0.3, mu_s = 0.5, eta_h = 0.006, eta_i = 0.006, K = 30)
set.seed(141)
sim1 <- BDR_sim(pars1, age = 5, dd_type = "species")
net1 <- sim1$tes
res$example <- list(pars = pars1, age = 5, seed = 141, newick = BDR_net2newick(net1), tips = tips_of(net1))

# ---- 2. exact likelihood: value at the true parameters for several truncations (nmax) and the time it takes ---------------------------------
nm <- c(9, 11, 13, 16, 20)
tab <- do.call(rbind, lapply(nm, function(n) {
  t0 <- proc.time()[["elapsed"]]
  ll <- BDR_loglik(pars1, c(n, 0, 0), net1, dd_type = "species")
  data.frame(nmax = n, loglik = ll, seconds = proc.time()[["elapsed"]] - t0)
}))
res$nmax_table <- tab

# ---- 3. maximum likelihood: parameters 2, 5, 6 and 7 free, the others fixed at their true values ----------------------------------------------
t0 <- proc.time()[["elapsed"]]
fit_ml <- BDR_ML(net1, initparsopt = c(2, 0.01, 0.01, 20), idparsopt = c(2, 5, 6, 7), idparsfix = c(1, 3, 4), parsfix = pars1[c(1, 3, 4)],
                 nmax = 16, dd_type = "species")
res$ml <- list(fit = fit_ml, minutes = (proc.time()[["elapsed"]] - t0) / 60, nmax = 16,
               loglik_truth = BDR_loglik(pars1, c(16, 0, 0), net1, dd_type = "species"))
print(fit_ml)

# ---- 4. slices of the likelihood: one parameter varied, the others fixed at the maximum likelihood estimates ---------------------------------
ml_pars <- unlist(fit_ml[1, c("lambda", "lambda_s0", "mu", "mu_s", "eta_h", "eta_i", "K")])
grid <- function(x, n = 13, f = 4) x * exp(seq(-log(f), log(f), length.out = n))
slices <- do.call(rbind, lapply(c(2, 5, 6, 7), function(j) {
  v <- grid(ml_pars[j]); nmj <- 16
  ll <- vapply(v, function(x) { p <- ml_pars; p[j] <- x
    tryCatch(BDR_loglik(p, c(nmj, 0, 0), net1, dd_type = "species"), error = function(e) NA_real_) }, numeric(1))   # NA if the value is not allowed (K below the number of tips)
  data.frame(index = j, parameter = names(ml_pars)[j], value = v, loglik = ll)
}))
res$slices <- slices

# ---- 5. neural network on the same network and on a large network ---------------------------------------------------------------------------
res$nn_small <- BDR_NN(net1, dd_type = "species", model = model_file, seed = 1, n_draws = 2000)

pars2 <- c(lambda = 2.0, lambda_s0 = 10, mu = 0.2, mu_s = 0.5, eta_h = 0.0008, eta_i = 0.0008, K = 120)
set.seed(1)
sim2 <- BDR_sim(pars2, age = 5, dd_type = "species")
res$example_large <- list(pars = pars2, age = 5, seed = 1, newick = BDR_net2newick(sim2$tes), tips = tips_of(sim2$tes))
res$nn_large <- BDR_NN(sim2$tes, dd_type = "species", model = model_file, seed = 1, n_draws = 2000)

# ---- 6. how reliable is the neural network? 60 simulated networks with known parameters --------------------------------------------------------
set.seed(2026)
runif_log <- function(n, lo, hi) exp(runif(n, log(lo), log(hi)))
rows <- list(); tried <- 0
while (length(rows) < 60) {
  tried <- tried + 1
  K <- runif_log(1, 20, 200)
  p <- c(lambda = runif_log(1, 0.5, 4), lambda_s0 = runif_log(1, 3, 30), mu = runif_log(1, 0.05, 1), mu_s = runif_log(1, 0.1, 2),
         eta_h = runif_log(1, 0.01, 0.5) / K, eta_i = runif_log(1, 0.01, 0.5) / K, K = K)
  s <- BDR_sim(p, age = 5, dd_type = "species")$tes
  S <- tips_of(s)
  if (S < 8 || S > 300) next
  f <- BDR_NN(s, dd_type = "species", model = model_file, seed = length(rows) + 1, n_draws = 2000, check = FALSE)$summary[1:7, ]
  r <- s$reticulations
  rows[[length(rows) + 1]] <- data.frame(id = length(rows) + 1, tips = S, n_hyb = sum(r$type == "hybridization"), n_intro = sum(r$type == "introgression"),
    parameter = c("lambda", "lambda_s", "mu", "mu_s", "eta_h", "eta_i", "K"), truth = unname(p),
    median = f$median_per_time, lower = f$lower_per_time, upper = f$upper_per_time)
}
res$calibration <- do.call(rbind, rows)
res$calibration_info <- list(tried = tried, age = 5,
  ranges = "lambda 0.5-4, lambda_s 3-30, mu 0.05-1, mu_s 0.1-2, eta*K 0.01-0.5 (both), K 20-200 (all log-uniform); 8 to 300 tips")

saveRDS(res, out_file, compress = "xz")
cat("written", out_file, format(file.size(out_file), big.mark = ","), "bytes\n")
