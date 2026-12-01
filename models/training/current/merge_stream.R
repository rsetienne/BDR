# Merge the pool files of the simulation tasks into the binary files for training, WITHOUT holding all networks in memory.
#   Rscript merge_stream.R <species|population> <pool folder> <output folder> <number of training tasks>
# Training pools:  pool_<dd>_000.rds ... pool_<dd>_<ntasks-1>.rds (in this order);  the check pool pool_<dd>_<ntasks>.rds goes last and is the held-out check set.
# Writes: X.bin (n x 69 float32, row-major), Z.bin (n x 7 float32; z = ln(parameter): the natural scale of a lognormal prior), dims.txt ("n 69 7 n_train"),
#         meta_train.rds, meta_check.rds (seed, the 7 parameters, tips, reticulation counts), sim_summary.rds (counts of draws and rejections, rejected draws),
#         prior.rds (the prior used), data_summary.txt.
a <- commandArgs(TRUE); dd <- a[1]; pd <- a[2]; out <- a[3]; nt <- as.integer(a[4])
source("prior_def.R")
files <- file.path(pd, sprintf("pool_%s_%03d.rds", dd, 0:nt)); stopifnot(all(file.exists(files)))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cx <- file(file.path(out, "X.bin"), "wb"); cz <- file(file.path(out, "Z.bin"), "wb")
meta <- vector("list", nt + 1); stats <- vector("list", nt + 1); fails <- list(); nrows <- integer(nt + 1); zs1 <- rep(0, 7); zs2 <- rep(0, 7); ntot <- 0
for (i in seq_along(files)) {
  res <- readRDS(files[i]); stopifnot(res$dd == dd); M <- res$M; n <- nrow(M); stopifnot(!anyNA(M))
  Z <- log(M[, prior_par]); X <- M[, 15:83]; stopifnot(ncol(X) == 69, all(is.finite(X)), all(is.finite(Z)), all(M[, "tips"] >= MIN_TIPS & M[, "tips"] <= MAX_TIPS))
  writeBin(as.numeric(t(X)), cx, size = 4); writeBin(as.numeric(t(Z)), cz, size = 4)
  meta[[i]] <- M[, 1:14]; nrows[i] <- n; if (i <= nt) { zs1 <- zs1 + colSums(Z); zs2 <- zs2 + colSums(Z^2); ntot <- ntot + n }
  stats[[i]] <- data.frame(file = basename(files[i]), accepted = n, draws = res$draws, too_small = res$nsmall, too_large = res$nlarge, too_many_species = res$nmany,
                           no_survival = res$nfail, time_limit = res$ntime, seconds = res$secs, seed0 = res$seed0)
  if (!is.null(res$fails)) fails[[length(fails) + 1]] <- cbind(file = i, res$fails)
  cat(sprintf("%s: %d networks\n", basename(files[i]), n))
}
close(cx); close(cz)
seeds <- unlist(lapply(meta, function(m) m[, "seed"])); if (anyDuplicated(seeds)) stop("duplicate seeds in the pools")
n_train <- sum(nrows[1:nt]); n_all <- sum(nrows)
writeLines(paste(n_all, 69, 7, n_train), file.path(out, "dims.txt"))
saveRDS(do.call(rbind, meta[1:nt]), file.path(out, "meta_train.rds")); saveRDS(meta[[nt + 1]], file.path(out, "meta_check.rds"))
S <- do.call(rbind, stats); saveRDS(list(per_file = S, fails = if (length(fails)) do.call(rbind, fails) else NULL), file.path(out, "sim_summary.rds"))
saveRDS(list(type = "lognormal", par = prior_par, L = prior_L, U = prior_U, meanlog = prior_meanlog, sdlog = prior_sdlog, min_tips = MIN_TIPS, max_tips = MAX_TIPS, max_species = MAX_SPECIES), file.path(out, "prior.rds"))
tot <- colSums(S[, c("accepted", "draws", "too_small", "too_large", "too_many_species", "no_survival", "time_limit", "seconds")])
zm <- zs1 / ntot; zsd <- sqrt(zs2 / ntot - zm^2)
txt <- c(sprintf("model %s: %d training networks + %d check networks (%d rows)", dd, n_train, nrows[nt + 1], n_all),
         sprintf("draws %d, accepted %d (%.1f%%), too small (< %d tips) %d, too large (> %d tips) %d, stopped at %d species %d, no surviving clade in 1e5 tries %d, stopped by the 60 s limit %d; simulation time %.1f core-hours",
                 tot[["draws"]], tot[["accepted"]], 100 * tot[["accepted"]] / tot[["draws"]], MIN_TIPS, tot[["too_small"]], MAX_TIPS, tot[["too_large"]], as.integer(MAX_SPECIES), tot[["too_many_species"]],
                 tot[["no_survival"]], tot[["time_limit"]], tot[["seconds"]] / 3600),
         "lognormal prior: z = ln(parameter); the training networks have mean of z (ln parameter):", paste(round(zm, 3), collapse = " "),
         "   (the prior alone would give):", paste(round(prior_meanlog, 3), collapse = " "), "sd of z:", paste(round(zsd, 3), collapse = " "), "   (prior alone: sdlog)", paste(round(prior_sdlog, 3), collapse = " "))
writeLines(txt, file.path(out, "data_summary.txt")); cat(txt, sep = "\n")
