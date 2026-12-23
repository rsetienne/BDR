# BDR_vignette_precompute_population.R
#
# Adds the element 'population' (the worked example of dd_type = "population") to the file BDR_vignette_results.rds that the vignette
# "BDR-introduction" reads. The results of the species example (made by BDR_vignette_precompute.R) are kept exactly as they are.
# The maximum likelihood fits take about half an hour, so the vignette cannot do it while it is built. Everything here is made
# by the functions of the package, with the seeds given below, so the file can be made again:
#
#   Rscript BDR_vignette_precompute_population.R <folder with BDR_NN_NSF_population_v2.rds> <existing results file> <output file>
#
# (the model file is the one of BDR_nn_download_model("NSF_population"); the existing results file is the one that BDR_vignette_precompute.R made).
# The file in the package was first made with the GM version 3 model (BDR_NN_population_v3.rds), which is no longer distributed (BDR 1.1.1);
# its neural network result was made again with NSF version 2 by BDR_vignette_refresh_nn.R (BDR 1.0.31).
args <- commandArgs(trailingOnly = TRUE)
model_file <- file.path(args[1], "BDR_NN_NSF_population_v2.rds")
in_file    <- args[2]
out_file   <- if (length(args) >= 3) args[3] else in_file
suppressPackageStartupMessages(library(BDR))
stopifnot(file.exists(model_file), file.exists(in_file))
tips_of <- function(net) sum(net$nodes$type == "tip")
res <- readRDS(in_file)
pop <- list(info = list(BDR_version = as.character(packageVersion("BDR")), R_version = R.version.string, date = as.character(Sys.Date()),
                        model_file = basename(model_file)))

# ---- 1. the example network (population model: the number of subpopulations N is what the carrying capacity K limits) ----------------------
pars <- c(lambda = 1.0, lambda_s0 = 5, mu = 0.3, mu_s = 0.5, eta_h = 0.006, eta_i = 0.006, K = 30)
set.seed(50)
sim <- BDR_sim(pars, age = 5, dd_type = "population")
net <- sim$tes
r <- net$reticulations
pop$example <- list(pars = pars, age = 5, seed = 50, newick = BDR_net2newick(net), tips = tips_of(net),
                    n_hyb = sum(r$type == "hybridization"), n_intro = sum(r$type == "introgression"))

# ---- 2. exact likelihood at the true parameters for several truncations (nmax) and the time it takes --------------------------------------
nm <- c(9, 12, 16, 20)
pop$nmax_table <- do.call(rbind, lapply(nm, function(n) {
  t0 <- proc.time()[["elapsed"]]
  ll <- BDR_loglik(pars, c(n, 0, 0), net, dd_type = "population")
  data.frame(nmax = n, loglik = ll, seconds = proc.time()[["elapsed"]] - t0)
}))
print(pop$nmax_table)

# ---- 3. maximum likelihood: parameters 5, 6 and 7 free (hybridization rate, introgression rate, K), the other four fixed at their true values -----
# (nmax = 12). The search with parameter 2, the subdivision rate, free as well does not converge for this network (step 6).
t0 <- proc.time()[["elapsed"]]
fit_ml <- BDR_ML(net, initparsopt = c(0.01, 0.01, 25), idparsopt = c(5, 6, 7), idparsfix = c(1, 2, 3, 4), parsfix = pars[1:4],
                 nmax = 12, dd_type = "population")
minutes <- (proc.time()[["elapsed"]] - t0) / 60
print(fit_ml)
ml_pars <- unlist(fit_ml[1, c("lambda", "lambda_s0", "mu", "mu_s", "eta_h", "eta_i", "K")])
# does the answer depend on the truncation? log-likelihood at the truth and at the estimates for larger nmax
chk <- do.call(rbind, lapply(c(12, 16, 20), function(n)
  data.frame(nmax = n, loglik_truth = BDR_loglik(pars, c(n, 0, 0), net, dd_type = "population"),
             loglik_ml = BDR_loglik(ml_pars, c(n, 0, 0), net, dd_type = "population"))))
print(chk)
pop$ml <- list(fit = fit_ml, minutes = minutes, nmax = 12, loglik_truth = chk$loglik_truth[chk$nmax == 12], check = chk)

# ---- 4. slices of the likelihood: one parameter varied, the others fixed at the maximum likelihood estimates (parameter 2 stays at its true value) --
grid <- function(x, n = 13, f = 4) x * exp(seq(-log(f), log(f), length.out = n))
pop$slices <- do.call(rbind, lapply(c(2, 5, 6, 7), function(j) {
  v <- grid(ml_pars[j])
  ll <- vapply(v, function(x) { p <- ml_pars; p[j] <- x
    tryCatch(BDR_loglik(p, c(12, 0, 0), net, dd_type = "population"), error = function(e) NA_real_) }, numeric(1))   # NA if the value is not allowed
  data.frame(index = j, parameter = names(ml_pars)[j], value = v, loglik = ll)
}))

# ---- 5. neural network (the model that was trained for dd_type = "population") on the same network -------------------------------------------
pop$nn <- BDR_NN(net, dd_type = "population", model = model_file, seed = 1, n_draws = 2000)
print(pop$nn)

res$population <- pop
saveRDS(res, out_file, compress = "xz")                 # everything but step 6 is saved here already
cat("written (without step 6)", out_file, format(file.size(out_file), big.mark = ","), "bytes\n")

# ---- 6. the search with the same four free parameters as in the species example (2, 5, 6 and 7), limited to 60 iterations ----------------------------
# It does not converge: the subdivision rate keeps increasing while K decreases towards the number of species, and the log-likelihood
# keeps increasing slowly, so there is no finite maximum. (An earlier search without the limit was stopped by hand after 158 iterations, about 50 minutes:
# it had followed the same path, with the subdivision rate at 1019, K at 12.2 and the log-likelihood at -28.339.)
t0 <- proc.time()[["elapsed"]]
trace_lines <- utils::capture.output(
  fit_ml4 <- suppressWarnings(BDR_ML(net, initparsopt = c(2, 0.01, 0.01, 25), idparsopt = c(2, 5, 6, 7), idparsfix = c(1, 3, 4), parsfix = pars[c(1, 3, 4)],
                                     nmax = 12, maxiter = 60, dd_type = "population")))
cat(trace_lines, sep = "\n")
print(fit_ml4)
# the path of the search: BDR_ML prints one line per iteration (iteration, the four free parameters, the log-likelihood, the step of the simplex)
tl <- trace_lines[grepl("^[0-9]+ [-0-9.e]+ [-0-9.e]+ [-0-9.e]+ [-0-9.e]+ [-0-9.e]+ ", trace_lines)]
tr <- do.call(rbind, lapply(strsplit(tl, " "), function(z) as.numeric(z[1:6])))
trace <- data.frame(iteration = tr[, 1], lambda_s0 = tr[, 2], eta_h = tr[, 3], eta_i = tr[, 4], K = tr[, 5], loglik = tr[, 6])
# BDR_ML does not return the estimates of a search that did not converge (conv is not 0, all values are -1), as DDD::dd_ML; the best point
# at the end of the search is the last line of the path.
last <- trace[nrow(trace), ]
ml4_pars <- c(lambda = pars[["lambda"]], lambda_s0 = last$lambda_s0, mu = pars[["mu"]], mu_s = pars[["mu_s"]], eta_h = last$eta_h, eta_i = last$eta_i, K = last$K)
pop$ml4 <- list(conv = fit_ml4$conv, trace = trace, pars = ml4_pars, loglik = last$loglik, minutes = (proc.time()[["elapsed"]] - t0) / 60, nmax = 12, maxiter = 60,
                loglik_truth = pop$ml$loglik_truth)
# Is the high log-likelihood at the end of this search a property of the model or an error of the computation? Evaluate it again
# with a larger nmax, with another solver and with stricter tolerances.
ll_at <- function(pars2, ...) BDR_loglik(ml4_pars, pars2, net, dd_type = "population", ...)
pop$ml4$check <- data.frame(
  setting = c("as in the search (nmax = 12)", "nmax = 16", "other solver (Cash-Karp), nmax = 12", "stricter tolerances, nmax = 12"),
  loglik = c(ll_at(c(12, 0, 0)), ll_at(c(16, 0, 0)), ll_at(c(12, 0, 0), methode = "odeint::runge_kutta_cash_karp54"),
             ll_at(c(12, 0, 0, 1e-16, 1e-13))))
print(pop$ml4$check)
res$population <- pop
saveRDS(res, out_file, compress = "xz")
cat("written", out_file, format(file.size(out_file), big.mark = ","), "bytes\n")
