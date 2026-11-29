# Merge the pool files of the simulation tasks into the binary files for training, WITHOUT holding all networks in memory (VERSION 4: 70 inputs).
#   Rscript merge_stream.R <species|population> <pool folder> <output folder> <number of training tasks>
# Training pools:  pool_<dd>_000.rds ... pool_<dd>_<ntasks-1>.rds (in this order);  the check pool pool_<dd>_<ntasks>.rds goes last and is the held-out check set.
# Writes: X.bin (n x 70 float32, row-major: the 69 summary numbers and log(all extant species / sampled species)), Z.bin (n x 7 float32; z = ln(parameter)),
#         dims.txt ("n 70 7 n_train"; written last, so its presence means that the merge is complete),
#         meta_train.bin (n_train x 16 float64, row-major) with meta_columns.txt (seed, fraction, the 7 parameters, tips, extant species, reticulation counts),
#         meta_check.rds (the same for the check networks), sim_summary.rds (counts of draws and rejections, rejected draws), prior.rds (the prior used), data_summary.txt.
# Version 3 kept the meta data of the training networks in memory and wrote meta_train.rds; with 40 million networks it is written to a binary file pool by pool.
a <- commandArgs(TRUE); dd <- a[1]; pd <- a[2]; out <- a[3]; nt <- as.integer(a[4])
source("prior_def.R")
files <- file.path(pd, sprintf("pool_%s_%03d.rds", dd, 0:nt)); miss <- files[!file.exists(files)]
if (length(miss)) stop(length(miss), " pool file(s) missing, for example ", basename(miss[1]), ": run the simulation tasks again (submit_nn.sh skips the finished ones)")
dir.create(out, showWarnings = FALSE, recursive = TRUE); unlink(file.path(out, "dims.txt"))
NIN <- 70L; meta_cols <- c("seed", "fraction", prior_par, "tips", "extant", "nh", "nhv", "ni", "niv", "nret")
cx <- file(file.path(out, "X.bin"), "wb"); cz <- file(file.path(out, "Z.bin"), "wb"); cm <- file(file.path(out, "meta_train.bin"), "wb")
stats <- vector("list", nt + 1); fails <- list(); nrows <- integer(nt + 1); zs1 <- rep(0, 7); zs2 <- rep(0, 7); ntot <- 0; seeds <- vector("list", nt + 1)
fr_breaks <- c(-Inf, 0.2, 0.4, 0.6, 0.8, 1 - 1e-12, Inf); fr_counts <- 0; t0 <- Sys.time()
for (i in seq_along(files)) {
  res <- readRDS(files[i]); stopifnot(res$dd == dd, identical(res$version, 4L)); M <- res$M; n <- nrow(M); stopifnot(!anyNA(M))
  stopifnot(identical(colnames(M)[seq_along(meta_cols)], meta_cols), identical(colnames(M)[length(meta_cols) + 1:69], BDR:::BDR_nn_feature_names()), colnames(M)[ncol(M)] == "log_missing_ratio")
  Z <- log(M[, prior_par]); X <- M[, length(meta_cols) + 1:NIN]
  stopifnot(ncol(X) == NIN, all(is.finite(X)), all(is.finite(Z)), all(M[, "tips"] >= MIN_TIPS & M[, "tips"] <= MAX_TIPS), all(M[, "extant"] >= M[, "tips"]),
            isTRUE(all.equal(X[, NIN], log(M[, "extant"] / M[, "tips"]), tolerance = 1e-12)))
  writeBin(as.numeric(t(X)), cx, size = 4); writeBin(as.numeric(t(Z)), cz, size = 4)
  if (i <= nt) { writeBin(as.numeric(t(M[, meta_cols])), cm, size = 8); zs1 <- zs1 + colSums(Z); zs2 <- zs2 + colSums(Z^2); ntot <- ntot + n
                 fr_counts <- fr_counts + tabulate(cut(M[, "tips"] / M[, "extant"], fr_breaks, labels = FALSE), length(fr_breaks) - 1) }
  else saveRDS(M[, meta_cols], file.path(out, "meta_check.rds"))
  nrows[i] <- n; seeds[[i]] <- M[, "seed"]
  stats[[i]] <- data.frame(file = basename(files[i]), accepted = n, draws = res$draws, too_small = res$nsmall, too_large = res$nlarge, too_many_species = res$nmany,
                           no_survival = res$nfail, time_limit = res$ntime, seconds = res$secs, seed0 = res$seed0, complete = sum(M[, "extant"] == M[, "tips"]))
  if (!is.null(res$fails)) fails[[length(fails) + 1]] <- cbind(file = i, res$fails)
  if (i %% 20 == 0 || i == length(files)) cat(sprintf("%s: %d of %d pool files, %.1f min\n", basename(files[i]), i, length(files), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
close(cx); close(cz); close(cm)
seeds <- unlist(seeds); if (anyDuplicated(seeds)) stop("duplicate seeds in the pools"); rm(seeds)
n_train <- sum(nrows[1:nt]); n_all <- sum(nrows)
writeLines(meta_cols, file.path(out, "meta_columns.txt"))
S <- do.call(rbind, stats); saveRDS(list(per_file = S, fails = if (length(fails)) do.call(rbind, fails) else NULL), file.path(out, "sim_summary.rds"))
saveRDS(list(type = "lognormal", par = prior_par, L = prior_L, U = prior_U, meanlog = prior_meanlog, sdlog = prior_sdlog, min_tips = MIN_TIPS, max_tips = MAX_TIPS, max_species = MAX_SPECIES,
             p_complete = P_COMPLETE, f_min = F_MIN, n_inputs = NIN), file.path(out, "prior.rds"))
tot <- colSums(S[, c("accepted", "draws", "too_small", "too_large", "too_many_species", "no_survival", "time_limit", "seconds", "complete")])
zm <- zs1 / ntot; zsd <- sqrt(zs2 / ntot - zm^2)
txt <- c(sprintf("model %s: %d training networks + %d check networks (%d rows), %d inputs", dd, n_train, nrows[nt + 1], n_all, NIN),
         sprintf("draws %d, accepted %d (%.1f%%), too small (< %d sampled tips) %d, too large (> %d tips) %d, stopped at %d species %d, no surviving clade in 1e5 tries %d, stopped by the 60 s limit %d; simulation time %.1f core-hours",
                 tot[["draws"]], tot[["accepted"]], 100 * tot[["accepted"]] / tot[["draws"]], MIN_TIPS, tot[["too_small"]], MAX_TIPS, tot[["too_large"]], as.integer(MAX_SPECIES), tot[["too_many_species"]],
                 tot[["no_survival"]], tot[["time_limit"]], tot[["seconds"]] / 3600),
         sprintf("missing species (sampling fraction 1 with probability %.2f, otherwise uniform from %.2f to 1): %.1f%% of all accepted networks have no missing species", P_COMPLETE, F_MIN, 100 * tot[["complete"]] / tot[["accepted"]]),
         paste0("training networks by share of the extant species in the network (tips / extant):  below 0.2: ", fr_counts[1], ";  0.2-0.4: ", fr_counts[2], ";  0.4-0.6: ", fr_counts[3],
                ";  0.6-0.8: ", fr_counts[4], ";  0.8 to below 1: ", fr_counts[5], ";  1 (complete): ", fr_counts[6]),
         "lognormal prior: z = ln(parameter); the training networks have mean of z (ln parameter):", paste(round(zm, 3), collapse = " "),
         "   (the prior alone would give):", paste(round(prior_meanlog, 3), collapse = " "), "sd of z:", paste(round(zsd, 3), collapse = " "), "   (prior alone: sdlog)", paste(round(prior_sdlog, 3), collapse = " "))
writeLines(txt, file.path(out, "data_summary.txt")); cat(txt, sep = "\n")
writeLines(paste(n_all, NIN, 7, n_train), file.path(out, "dims.txt"))          # last: its presence means that the merge is complete
