# Tests that the installed BDR can be used by the scripts of this folder.  It changes nothing.   Rscript check_BDR.R
# Prints the version, whether the 9 functions that the scripts call exist, and a small simulation whose result must be the same as in the run that made the published models
# (the same 34 tips and the same 69 numbers: the simulation and the summary numbers are not allowed to change between BDR versions, or the networks of the run
# could no longer be regenerated).  Stops with an error (exit code 1) at the first difference, so that nothing is submitted with a package that does not fit.
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressMessages(library(BDR))
bad <- character(0); say <- function(...) cat(..., "\n", sep = "")
v <- as.character(packageVersion("BDR")); say("BDR ", v, "   (needs 1.0.9 or later)")
if (package_version(v) < "1.0.9") bad <- c(bad, "BDR is older than 1.0.9")
ns <- asNamespace("BDR")
fun <- c("BDR_nn_read_member", "BDR_nn_logp", "BDR_nn_feature_names", "BDR_sim_tes", "BDR_nn_features", "BDR_nn_lognormal_prior", "BDR_nn_build_model", "BDR_nn_par_names", "BDR_nn_posterior")
miss <- fun[!vapply(fun, exists, NA, envir = ns, inherits = FALSE)]
say("functions that the scripts call: ", length(fun) - length(miss), " of ", length(fun), " found", if (length(miss)) paste0("   MISSING: ", paste(miss, collapse = ", ")) else "")
if (length(miss)) bad <- c(bad, paste("missing functions:", paste(miss, collapse = ", ")))
if (!length(miss)) {
  set.seed(1)
  s <- BDR:::BDR_sim_tes(c(10, 30, 1, 3, 0.05, 0.05, 40), age = 1, soc = 2, dd_type = "species", maxtries = 1000)
  f <- BDR_nn_features(s$tes)
  say("one simulated network: status ", s$status, ", tips ", s$n_extant, ", ", length(f), " summary numbers, first four ", paste(round(f[1:4], 4), collapse = " "))
  if (!identical(s$status, "ok") || s$n_extant != 34L) bad <- c(bad, "the test network is not the expected one (status ok, 34 tips)")
  if (length(f) != 69L || !isTRUE(all.equal(unname(round(f[1:4], 4)), c(3.5264, 1.9459, 1.6094, 0.1765)))) bad <- c(bad, "the summary numbers are not the expected ones (69 numbers, first four 3.5264 1.9459 1.6094 0.1765)")
  set.seed(1)
  s2 <- BDR:::BDR_sim_tes(c(40, 500, 0.5, 5, 0.5, 0.5, 400), age = 1, soc = 2, dd_type = "species", maxtries = 1000, max_species = 5)
  say("species limit: ", s2$status); if (!identical(s2$status, "too many species")) bad <- c(bad, "the limit on the number of species does not work as expected")
  p <- BDR:::BDR_nn_lognormal_prior(); say("lognormal prior for mu: meanlog ", round(p$meanlog[3], 3), ", sdlog ", round(p$sdlog[3], 3))
  if (!isTRUE(all.equal(c(p$meanlog[3], p$sdlog[3]), c(-1.151, 1.762), tolerance = 1e-3))) bad <- c(bad, "the default lognormal prior is not the one of the run")
  src <- tryCatch(readLines("prior_def.R"), error = function(e) NULL)
  if (!is.null(src)) { e <- new.env(); sys.source("prior_def.R", e)
    pr <- BDR:::BDR_nn_lognormal_prior(unname(e$prior_L), unname(e$prior_U))
    say("prior_def.R and BDR agree on the lognormal prior: ", isTRUE(all.equal(unname(pr$meanlog), unname(e$prior_meanlog))) && isTRUE(all.equal(unname(pr$sdlog), unname(e$prior_sdlog))))
    if (!isTRUE(all.equal(unname(pr$meanlog), unname(e$prior_meanlog)))) bad <- c(bad, "prior_def.R and BDR give different priors") }
}
if (length(bad)) { say("\nWRONG: ", paste(bad, collapse = "; "), "\nDo not submit anything with this package."); quit(status = 1) }
say("\nOK: the package fits these scripts.")
