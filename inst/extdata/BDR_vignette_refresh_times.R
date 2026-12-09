# BDR_vignette_refresh_times.R
#
# Repeats the parts of the stored results of the vignette "BDR-introduction" that depend on how fast the likelihood is computed:
# the tables with the time of one evaluation for several nmax, and the three maximum likelihood searches (their results and the
# time that they took).  Everything else in the file (the slices of the likelihood, the results of the neural networks, the
# calibration) is kept as it is.  The calls are the ones of BDR_vignette_precompute.R and BDR_vignette_precompute_population.R.
#
# Version 1.0.16 made the likelihood many times faster (the default method "uniformization" and the rewritten direct
# right-hand side), so the times that were stored by versions 1.0.10 and 1.0.11 were no longer the times of the package.
#
#   Rscript BDR_vignette_refresh_times.R <BDR_vignette_results.rds> [<output file>]
#
# It takes about two minutes.  Use an installed package (R CMD INSTALL), not devtools::load_all(): load_all() compiles the C++
# code without optimization, and the times would be several times too long.
args <- commandArgs(trailingOnly = TRUE)
in_file <- args[1]; out_file <- if (length(args) >= 2) args[2] else in_file
suppressPackageStartupMessages(library(BDR))
res <- readRDS(in_file)
timed <- function(expr) { t0 <- proc.time()[["elapsed"]]; v <- expr; list(value = v, seconds = proc.time()[["elapsed"]] - t0) }

# ---- the species example (Sections 3, 5 and 6 of the vignette) ---------------------------------------------------------------------------
pars1 <- res$example$pars
set.seed(res$example$seed); net1 <- BDR_sim(pars1, age = res$example$age, dd_type = "species")$tes
stopifnot(identical(BDR_net2newick(net1), res$example$newick))                 # the same network as in the stored results
invisible(BDR_loglik(pars1, c(5, 0, 0), net1, dd_type = "species"))            # (so that the first row of the table does not include the loading of the code)
old <- res$nmax_table
res$nmax_table <- do.call(rbind, lapply(old$nmax, function(n) {
  r <- timed(BDR_loglik(pars1, c(n, 0, 0), net1, dd_type = "species"))
  data.frame(nmax = n, loglik = r$value, seconds = r$seconds)
}))
stopifnot(max(abs(res$nmax_table$loglik - old$loglik)) < 1e-6)                 # the likelihood itself has not changed
r <- timed(BDR_ML(net1, initparsopt = c(2, 0.01, 0.01, 20), idparsopt = c(2, 5, 6, 7), idparsfix = c(1, 3, 4), parsfix = pars1[c(1, 3, 4)],
                  nmax = res$ml$nmax, dd_type = "species"))
cat("species example: estimates before and now\n"); print(rbind(res$ml$fit, r$value), digits = 8)
res$ml$fit <- r$value; res$ml$minutes <- r$seconds / 60
res$ml$loglik_truth <- BDR_loglik(pars1, c(res$ml$nmax, 0, 0), net1, dd_type = "species")

# ---- the population example (Section 10 of the vignette) ---------------------------------------------------------------------------------
pop <- res$population
pars <- pop$example$pars
set.seed(pop$example$seed); net <- BDR_sim(pars, age = pop$example$age, dd_type = "population")$tes
stopifnot(identical(BDR_net2newick(net), pop$example$newick))
old <- pop$nmax_table
pop$nmax_table <- do.call(rbind, lapply(old$nmax, function(n) {
  r <- timed(BDR_loglik(pars, c(n, 0, 0), net, dd_type = "population"))
  data.frame(nmax = n, loglik = r$value, seconds = r$seconds)
}))
stopifnot(max(abs(pop$nmax_table$loglik - old$loglik)) < 1e-6)
r <- timed(BDR_ML(net, initparsopt = c(0.01, 0.01, 25), idparsopt = c(5, 6, 7), idparsfix = c(1, 2, 3, 4), parsfix = pars[1:4],
                  nmax = pop$ml$nmax, dd_type = "population"))
cat("population example, three free parameters: estimates before and now\n"); print(rbind(pop$ml$fit, r$value), digits = 8)
pop$ml$fit <- r$value; pop$ml$minutes <- r$seconds / 60
# the search with four free parameters, limited to 60 iterations (it does not converge; see BDR_vignette_precompute_population.R)
t0 <- proc.time()[["elapsed"]]
trace_lines <- utils::capture.output(
  fit_ml4 <- suppressWarnings(BDR_ML(net, initparsopt = c(2, 0.01, 0.01, 25), idparsopt = c(2, 5, 6, 7), idparsfix = c(1, 3, 4), parsfix = pars[c(1, 3, 4)],
                                     nmax = pop$ml4$nmax, maxiter = pop$ml4$maxiter, dd_type = "population")))
minutes4 <- (proc.time()[["elapsed"]] - t0) / 60
tl <- trace_lines[grepl("^[0-9]+ [-0-9.e]+ [-0-9.e]+ [-0-9.e]+ [-0-9.e]+ [-0-9.e]+ ", trace_lines)]
tr <- do.call(rbind, lapply(strsplit(tl, " "), function(z) as.numeric(z[1:6])))
trace <- data.frame(iteration = tr[, 1], lambda_s0 = tr[, 2], eta_h = tr[, 3], eta_i = tr[, 4], K = tr[, 5], loglik = tr[, 6])
last <- trace[nrow(trace), ]
ml4_pars <- c(lambda = pars[["lambda"]], lambda_s0 = last$lambda_s0, mu = pars[["mu"]], mu_s = pars[["mu_s"]], eta_h = last$eta_h, eta_i = last$eta_i, K = last$K)
cat("population example, four free parameters: end of the path before and now\n")
print(rbind(pop$ml4$trace[nrow(pop$ml4$trace), ], last), digits = 10)
# the checks of the end point that are stored (larger nmax, another solver, stricter tolerances) were made at the old end point:
# they are kept only if the end point is the same
stopifnot(max(abs(ml4_pars / pop$ml4$pars - 1)) < 1e-8)
ll_end <- BDR_loglik(ml4_pars, c(pop$ml4$nmax, 0, 0), net, dd_type = "population")
stopifnot(abs(ll_end - pop$ml4$check$loglik[1]) < 1e-6)
pop$ml4$conv <- fit_ml4$conv; pop$ml4$trace <- trace; pop$ml4$pars <- ml4_pars; pop$ml4$loglik <- last$loglik; pop$ml4$minutes <- minutes4
res$population <- pop

res$info$times <- list(BDR_version = as.character(packageVersion("BDR")), R_version = R.version.string, date = as.character(Sys.Date()),
                       what = "the tables of nmax and the three maximum likelihood searches (species and population example) were made again")
saveRDS(res, out_file, compress = "xz")
cat("written", out_file, format(file.size(out_file), big.mark = ","), "bytes\n")
print(res$nmax_table); print(pop$nmax_table)
cat(sprintf("minutes: species search %.2f, population search (3 parameters) %.2f, population search (4 parameters) %.2f\n", res$ml$minutes, pop$ml$minutes, pop$ml4$minutes))
