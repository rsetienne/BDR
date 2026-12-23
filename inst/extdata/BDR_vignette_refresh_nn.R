# BDR_vignette_refresh_nn.R
#
# Makes the neural network results in BDR_vignette_results.rds again with the model that BDR_NN() uses by default since BDR 1.0.31: the neural
# spline flow (NSF), version 2. Up to BDR 1.0.30 these results were made with the Gaussian mixture (GM) version 3 models (BDR_vignette_precompute.R
# and BDR_vignette_precompute_population.R). Everything else in the file (the networks, the likelihoods, the maximum likelihood searches) is kept.
#
#   Rscript BDR_vignette_refresh_nn.R <folder with BDR_NN_NSF_species_v2.rds and BDR_NN_NSF_population_v2.rds> <results file> <output file>
#
# (the model files are those of BDR_nn_download_model("NSF_species") and BDR_nn_download_model("NSF_population")).
#
# What is made again, with the same calls as in the vignette:
#   * nn_small: the example network of Section 7 (9 tips), seed 1, 2000 draws;
#   * nn_large: the large network of Section 8, seed 1, 2000 draws;
#   * calibration: the 60 simulated networks of Section 9. In the first version the networks were simulated in the same loop as the estimates, and
#     BDR_NN(seed = ...) sets the seed of the random number generator, so the networks after the first one depended on how many random numbers the
#     model used. Here the 60 networks are simulated first (set.seed(2026), the same rules), and then estimated (seed = the number of the network),
#     so they no longer depend on the model. They are therefore not the same 60 networks as before;
#   * population$nn: the population example of Section 10, seed 1, 2000 draws.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: Rscript BDR_vignette_refresh_nn.R <model folder> <results file> <output file>")
f_sp  <- file.path(args[1], "BDR_NN_NSF_species_v2.rds")
f_pop <- file.path(args[1], "BDR_NN_NSF_population_v2.rds")
suppressPackageStartupMessages(library(BDR))
stopifnot(file.exists(f_sp), file.exists(f_pop), utils::packageVersion("BDR") >= "1.0.31")
res <- readRDS(args[2])
tips_of <- function(net) sum(net$nodes$type == "tip")
# the network as the vignette makes it: simulated with the seed of the vignette; if the simulator gives another network, the stored one
same_net <- function(sim_net, newick) if (identical(BDR_net2newick(sim_net), newick)) sim_net else BDR_newick2net(newick)

# ---- Section 7: the example network (species model) --------------------------------------------------------------------------------------------
set.seed(res$example$seed)
net1 <- same_net(BDR_sim(res$example$pars, age = res$example$age, dd_type = "species")$tes, res$example$newick)
res$nn_small <- BDR_NN(net1, dd_type = "species", model = f_sp, seed = 1, n_draws = 2000)

# ---- Section 8: the large network ----------------------------------------------------------------------------------------------------------------
set.seed(res$example_large$seed)
net2 <- same_net(BDR_sim(res$example_large$pars, age = res$example_large$age, dd_type = "species")$tes, res$example_large$newick)
res$nn_large <- BDR_NN(net2, dd_type = "species", model = f_sp, seed = 1, n_draws = 2000)

# ---- Section 9: 60 simulated networks with known parameters ---------------------------------------------------------------------------------------
set.seed(2026)
runif_log <- function(n, lo, hi) exp(runif(n, log(lo), log(hi)))
sims <- list(); tried <- 0
while (length(sims) < 60) {
  tried <- tried + 1
  K <- runif_log(1, 20, 200)
  p <- c(lambda = runif_log(1, 0.5, 4), lambda_s0 = runif_log(1, 3, 30), mu = runif_log(1, 0.05, 1), mu_s = runif_log(1, 0.1, 2),
         eta_h = runif_log(1, 0.01, 0.5) / K, eta_i = runif_log(1, 0.01, 0.5) / K, K = K)
  s <- BDR_sim(p, age = 5, dd_type = "species")$tes
  S <- tips_of(s)
  if (S < 8 || S > 300) next
  sims[[length(sims) + 1]] <- list(pars = p, net = s)
}
rows <- lapply(seq_along(sims), function(i) {
  s <- sims[[i]]$net; p <- sims[[i]]$pars; r <- s$reticulations
  f <- BDR_NN(s, dd_type = "species", model = f_sp, seed = i, n_draws = 2000, check = FALSE)$summary[1:7, ]
  data.frame(id = i, tips = tips_of(s), n_hyb = sum(r$type == "hybridization"), n_intro = sum(r$type == "introgression"),
             parameter = c("lambda", "lambda_s", "mu", "mu_s", "eta_h", "eta_i", "K"), truth = unname(p),
             median = f$median_per_time, lower = f$lower_per_time, upper = f$upper_per_time)
})
res$calibration <- do.call(rbind, rows)
res$calibration_info <- list(tried = tried, age = 5,
  ranges = "lambda 0.5-4, lambda_s 3-30, mu 0.05-1, mu_s 0.1-2, eta*K 0.01-0.5 (both), K 20-200 (all log-uniform); 8 to 300 tips",
  networks = "simulated first with set.seed(2026), then estimated with seed = the number of the network (since BDR 1.0.31)")

# ---- Section 10: the population example ----------------------------------------------------------------------------------------------------------
pe <- res$population$example
set.seed(pe$seed)
net_pop <- same_net(BDR_sim(pe$pars, age = pe$age, dd_type = "population")$tes, pe$newick)
res$population$nn <- BDR_NN(net_pop, dd_type = "population", model = f_pop, seed = 1, n_draws = 2000)

# ---- what was done ------------------------------------------------------------------------------------------------------------------------------------
nn_info <- list(BDR_version = as.character(utils::packageVersion("BDR")), R_version = R.version.string, date = as.character(Sys.Date()),
                model_files = basename(c(f_sp, f_pop)), md5 = unname(tools::md5sum(c(f_sp, f_pop))),
                previous_model_files = c(res$info$model_file, res$population$info$model_file),
                what = "the neural network results (nn_small, nn_large, calibration, population$nn) were made again with the NSF version 2 models")
res$info$model_file <- basename(f_sp); res$population$info$model_file <- basename(f_pop)
res$info$nn <- nn_info
saveRDS(res, args[3], compress = "xz")
cat("written", args[3], format(file.size(args[3]), big.mark = ","), "bytes; calibration networks tried:", tried, "\n")
