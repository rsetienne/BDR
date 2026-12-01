# Compares a model that was trained again with a model file that already exists (for example the published BDR_NN_species_v3.rds).  It changes nothing.
#   Rscript compare_models.R <species|population> <new model .rds> <other model .rds> <data folder of the new run>
# Example (production run, in this folder):
#   Rscript compare_models.R species BDR_NN_species_production.rds ../../BDR_NN_species_v3.rds run/data_species
# Two questions are answered.
#   1. Are the weights the same?  For every member of the ensemble: the largest difference between a weight of the new and of the other model, and whether all numbers are identical.
#      Only the weights of members with the same number are compared (member k of one model with member k of the other; both used torch.manual_seed(1000 + k)).
#   2. Are the two models equally good?  Both models score the held-out check networks of the new run (they were never used for training).  The check networks are the same as those
#      of the run that made the other model when the same seeds were used (the networks are regenerated exactly from the seeds).  For every network the loss -log q(true parameters)
#      of the ensemble is computed (the same loss as validate_prod.R, on the natural-logarithm scale of the parameters); the table gives the mean over the networks
#      for each model, the mean difference (new minus other; negative = the new model is better) and its standard error from the paired differences.
# What to expect: if the training were bit for bit the same, the weights are identical and the difference is 0.  Different software or hardware changes the order of the sums in
# single precision, so the weights then differ slightly and the training takes another path; the difference of the mean loss is then of the order of the differences between
# two trainings with different seeds (members of one ensemble), which the output of the training (summary.json, val_<model>.log) shows.  This is a judgement for you to make, not a test with a pass mark.
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressMessages(library(BDR))
a <- commandArgs(TRUE); if (length(a) < 4) stop("usage: Rscript compare_models.R <species|population> <new model .rds> <other model .rds> <data folder of the new run>")
dd <- a[1]; new <- readRDS(a[2]); old <- readRDS(a[3]); datadir <- a[4]
for (m in list(new, old)) stopifnot(inherits(m, "bdr_nn_model"), identical(m$dd_type, dd))
cat("model of the new run:   ", a[2], "\n   members", length(new$members), ", trained on", new$info$n_train, "networks, BDR", new$info$package_version, ", created", new$info$created, "\n")
cat("model to compare with:  ", a[3], "\n   members", length(old$members), ", trained on", old$info$n_train, "networks, BDR", old$info$package_version, ", created", old$info$created, "\n\n")

## 1. the weights
cat("1. Weights, member by member (largest absolute difference of any weight or bias):\n")
nk <- min(length(new$members), length(old$members))
if (length(new$members) != length(old$members)) cat("   (the numbers of members differ; the first", nk, "are compared)\n")
for (k in seq_len(nk)) {
  la <- new$members[[k]]$layers; lb <- old$members[[k]]$layers
  if (length(la) != length(lb) || !all(mapply(function(x, y) identical(dim(x$W), dim(y$W)), la, lb))) { cat(sprintf("   member %d: different architecture\n", k - 1)); next }
  dmax <- max(mapply(function(x, y) max(abs(x$W - y$W), abs(x$b - y$b)), la, lb)); same <- identical(la, lb)
  cat(sprintf("   member %d: %s, largest difference %.3g\n", k - 1, if (same) "IDENTICAL" else "not identical", dmax))
}
cat(sprintf("   standardization (means and sd of the inputs and of the parameters): largest difference %.3g\n\n",
            max(abs(new$x_mean - old$x_mean), abs(new$x_sd - old$x_sd), abs(new$z_mean - old$z_mean), abs(new$z_sd - old$z_sd))))

## 2. the loss on the check networks of the new run
dims <- as.integer(strsplit(readLines(file.path(datadir, "dims.txt")), " ")[[1]]); n_all <- dims[1]; n_train <- dims[4]; nc <- n_all - n_train
read_rows <- function(f, ncol, rows) { con <- file(f, "rb"); on.exit(close(con)); seek(con, (rows[1] - 1) * ncol * 4); matrix(readBin(con, "numeric", n = length(rows) * ncol, size = 4), ncol = ncol, byrow = TRUE) }
chk <- (n_train + 1):n_all; F <- read_rows(file.path(datadir, "X.bin"), 69, chk); Zc <- read_rows(file.path(datadir, "Z.bin"), 7, chk)
nll <- function(model) {                       # -log q(true z) of the ensemble (equal mixture of the members), as in validate_prod.R
  Xs <- sweep(sweep(F, 2, model$x_mean), 2, model$x_sd, "/"); Zs <- sweep(sweep(Zc, 2, model$z_mean), 2, model$z_sd, "/")
  lps <- sapply(model$members, function(m) BDR:::BDR_nn_logp(m, Xs, Zs)); mx <- apply(lps, 1, max)
  -(mx + log(rowSums(exp(lps - mx))) - log(ncol(lps))) + sum(log(model$z_sd)) }
loss_new <- nll(new); loss_old <- nll(old); d <- loss_new - loss_old
cat("2. Loss -log q(true parameters) on the", nc, "check networks of the new run (lower is better):\n")
cat(sprintf("   new model:    %.4f\n   other model:  %.4f\n   difference (new - other): %.4f  (standard error %.4f, from the paired differences of the networks)\n",
            mean(loss_new), mean(loss_old), mean(d), sd(d) / sqrt(length(d))))
cat(sprintf("   networks for which the new model has the lower loss: %.1f%%\n", 100 * mean(d < 0)))
