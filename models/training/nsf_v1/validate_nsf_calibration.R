#!/usr/bin/env Rscript
# Compare NSF and GM posterior calibration on the v4 held-out networks.
# Usage:
#   Rscript validate_nsf_calibration.R NSF.rds GM.rds DATA_DIR OUT_PREFIX \
#     [N_DRAWS=1000] [BLOCK=500] [N=all] [CHECKPOINT_EVERY=10]
# N may be "all" or a reproducible random sample of the held-out rows.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4L || length(args) > 8L) {
  stop("usage: validate_nsf_calibration.R NSF.rds GM.rds DATA_DIR OUT_PREFIX [N_DRAWS=1000] [BLOCK=500] [N=all] [CHECKPOINT_EVERY=10]", call. = FALSE)
}
nsf_file <- normalizePath(args[[1L]], mustWork = TRUE)
gm_file <- normalizePath(args[[2L]], mustWork = TRUE)
data_dir <- normalizePath(args[[3L]], mustWork = TRUE)
out_prefix <- args[[4L]]
n_draws <- if (length(args) >= 5L) as.integer(args[[5L]]) else 1000L
block_size <- if (length(args) >= 6L) as.integer(args[[6L]]) else 500L
n_arg <- if (length(args) >= 7L) args[[7L]] else "all"
checkpoint_every <- if (length(args) >= 8L) as.integer(args[[8L]]) else 10L
if (is.na(n_draws) || n_draws < 100L) stop("N_DRAWS must be at least 100", call. = FALSE)
if (is.na(block_size) || block_size < 1L) stop("BLOCK must be positive", call. = FALSE)
if (is.na(checkpoint_every) || checkpoint_every < 1L) stop("CHECKPOINT_EVERY must be positive", call. = FALSE)
if (!identical(n_arg, "all") && (is.na(suppressWarnings(as.integer(n_arg))) || as.integer(n_arg) < 1L))
  stop("N must be 'all' or a positive integer", call. = FALSE)

if (!requireNamespace("BDR", quietly = TRUE)) stop("Install the BDR package version that contains NSF inference", call. = FALSE)
posterior <- get("BDR_nn_posterior", envir = asNamespace("BDR"), inherits = FALSE)
par_names <- get("BDR_nn_par_names", envir = asNamespace("BDR"), inherits = FALSE)

dims <- scan(file.path(data_dir, "dims.txt"), what = integer(), quiet = TRUE)
if (length(dims) != 4L) stop("dims.txt must contain n_all, n_inputs, n_targets, and n_train", call. = FALSE)
n_all <- dims[[1L]]; n_inputs <- dims[[2L]]; n_targets <- dims[[3L]]; n_train <- dims[[4L]]
n_check <- n_all - n_train
if (n_inputs != 70L || n_targets != 7L || n_check < 1L) stop("unexpected v4 data dimensions", call. = FALSE)

read_check <- function(path, n_pool, n_check, ncol) {
  con <- file(path, "rb"); on.exit(close(con))
  seek(con, where = as.double(n_pool) * ncol * 4, origin = "start")
  n <- as.integer(n_check * ncol)
  x <- readBin(con, what = "numeric", n = n, size = 4, endian = "little")
  if (length(x) != n) stop("could not read all held-out rows from ", path, call. = FALSE)
  matrix(x, ncol = ncol, byrow = TRUE)
}
X_all <- read_check(file.path(data_dir, "X.bin"), n_train, n_check, n_inputs)
Z_all <- read_check(file.path(data_dir, "Z.bin"), n_train, n_check, n_targets)
meta <- as.data.frame(readRDS(file.path(data_dir, "meta_check.rds")))
if (nrow(meta) != n_check || !all(c("tips", "extant", par_names) %in% names(meta)))
  stop("meta_check.rds does not match the held-out data or lacks required columns", call. = FALSE)

n_eval <- if (identical(n_arg, "all")) n_check else min(as.integer(n_arg), n_check)
if (n_eval < n_check) {
  set.seed(20261222L)
  rows <- sort(sample.int(n_check, n_eval))
} else rows <- seq_len(n_check)
X <- X_all[rows, , drop = FALSE]
Z <- Z_all[rows, , drop = FALSE]
meta <- meta[rows, , drop = FALSE]
rm(X_all, Z_all)
gc()

S <- as.numeric(meta$tips)
Sx <- as.numeric(meta$extant)
truth <- log10(as.matrix(meta[, par_names, drop = FALSE]))
storage.mode(truth) <- "double"
truth_from_bin <- Z / log(10)
if (max(abs(truth - truth_from_bin)) > 1e-4) stop("meta_check.rds and Z.bin parameter values do not agree", call. = FALSE)
if (any(!is.finite(truth)) || any(!is.finite(X)) || any(!is.finite(Sx))) stop("non-finite held-out inputs or truths", call. = FALSE)
if (any(abs(X[, 70L] - log(Sx / S)) > 1e-5)) stop("the 70th input does not match tips/extant metadata", call. = FALSE)

fraction <- S / Sx
fraction_class <- cut(fraction,
  breaks = c(-Inf, 0.2, 0.4, 0.6, 0.8, 1 - 1e-12, Inf),
  labels = c("below 0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8 to <1", "1 (complete)"))
fraction_class <- factor(fraction_class, levels = rev(levels(fraction_class)))
if (anyNA(fraction_class)) stop("could not classify one or more sampling fractions", call. = FALSE)

models <- list(NSF = readRDS(nsf_file), GM = readRDS(gm_file))
files <- list(NSF = nsf_file, GM = gm_file)
for (id in names(models)) {
  model <- models[[id]]
  if (!inherits(model, "bdr_nn_model")) stop(id, " file is not a BDR_NN model", call. = FALSE)
  if (length(model$x_mean) != n_inputs) stop(id, " model does not have 70 inputs", call. = FALSE)
}
if (!identical(models$NSF$architecture, "NSF_RQS_COUPLING_V1")) stop("NSF model has an unexpected architecture", call. = FALSE)
if (!identical(models$NSF$dd_type, models$GM$dd_type)) stop("NSF and GM models have different dd_type values", call. = FALSE)
if (!models$NSF$dd_type %in% c("species", "population")) stop("model dd_type must be species or population", call. = FALSE)
data_dd <- sub("^data_", "", basename(data_dir))
if (data_dd %in% c("species", "population") && !identical(models$NSF$dd_type, data_dd))
  stop("model dd_type does not match DATA_DIR", call. = FALSE)

prior_width <- function(model) {
  pr <- model$prior
  if (is.null(pr) || is.null(pr$L) || is.null(pr$U)) return(rep(NA_real_, 7L))
  log10(unname(pr$U) / unname(pr$L))
}

summary_for <- function(med, lo90, hi90, coverage, ranks, share_outside, id, model, nd) {
  groups <- c(list(all = seq_len(n_eval)), setNames(lapply(levels(fraction_class), function(k) which(fraction_class == k)), levels(fraction_class)))
  pw <- prior_width(model)
  summary_rows <- list(); rank_rows <- list(); si <- 0L; ri <- 0L
  for (group_name in names(groups)) {
    ix <- groups[[group_name]]
    if (!length(ix)) next
    for (j in seq_len(7L)) {
      err <- med[ix, j] - truth[ix, j]
      rb <- pmin(10L, floor(ranks[ix, j] / (nd + 1) * 10) + 1L)
      hist <- tabulate(rb, nbins = 10L)
      expected <- length(ix) / 10
      si <- si + 1L
      summary_rows[[si]] <- data.frame(
        model = id, group = group_name, parameter = par_names[[j]], n_networks = length(ix), n_draws = nd,
        median_bias_log10 = mean(err), MAE_log10 = mean(abs(err)), RMSE_log10 = sqrt(mean(err^2)),
        cov50 = mean(coverage[ix, j, 1L]), cov80 = mean(coverage[ix, j, 2L]),
        cov90 = mean(coverage[ix, j, 3L]), cov95 = mean(coverage[ix, j, 4L]),
        mean_rel_width90 = if (is.finite(pw[[j]]) && pw[[j]] > 0) mean((hi90[ix, j] - lo90[ix, j]) / pw[[j]]) else NA_real_,
        mean_share_outside = mean(share_outside[ix]), share_outside_gt_1pct = mean(share_outside[ix] > 0.01),
        rank_chisq = sum((hist - expected)^2 / expected), stringsAsFactors = FALSE)
      ri <- ri + 1L
      rank_rows[[ri]] <- data.frame(model = id, group = group_name, parameter = par_names[[j]],
                                    rank_bin = seq_len(10L), n = hist, proportion = hist / length(ix),
                                    stringsAsFactors = FALSE)
    }
  }
  list(summary = do.call(rbind, summary_rows), ranks = do.call(rbind, rank_rows))
}

save_checkpoint <- function(path, object) {
  tmp <- paste0(path, ".", Sys.getpid(), ".tmp")
  saveRDS(object, tmp, compress = FALSE)
  if (!file.rename(tmp, path)) stop("could not replace calibration checkpoint: ", path, call. = FALSE)
}

run_model <- function(id, model, model_file) {
  md5 <- unname(tools::md5sum(model_file))
  checkpoint_file <- paste0(out_prefix, "_", id, "_calibration_checkpoint.rds")
  checkpoint <- NULL
  if (file.exists(checkpoint_file)) {
    checkpoint <- readRDS(checkpoint_file)
    valid <- identical(checkpoint$model, id) && identical(checkpoint$model_md5, md5) &&
      identical(checkpoint$n_eval, n_eval) && identical(checkpoint$n_draws, n_draws) &&
      identical(checkpoint$block_size, block_size) && identical(checkpoint$rows, rows)
    if (!valid) stop("checkpoint does not match this model or run settings: ", checkpoint_file, call. = FALSE)
    if (isTRUE(checkpoint$done)) {
      cat(id, "calibration was already completed; reusing checkpoint results\n")
      return(checkpoint$result)
    }
    cat(id, "resuming at held-out row", checkpoint$next_pos, "of", n_eval, "\n")
  }

  if (is.null(checkpoint)) {
    med <- lo90 <- hi90 <- matrix(NA_real_, n_eval, 7L)
    ranks <- matrix(NA_integer_, n_eval, 7L)
    coverage <- array(FALSE, c(n_eval, 7L, 4L))
    share_outside <- numeric(n_eval)
    next_pos <- 1L; blocks_done <- 0L
  } else {
    med <- checkpoint$med; lo90 <- checkpoint$lo90; hi90 <- checkpoint$hi90
    ranks <- checkpoint$ranks; coverage <- checkpoint$coverage; share_outside <- checkpoint$share_outside
    next_pos <- checkpoint$next_pos; blocks_done <- checkpoint$blocks_done
  }
  levels <- c(0.5, 0.8, 0.9, 0.95)
  pause_seconds <- suppressWarnings(as.numeric(Sys.getenv("BDR_CALIB_PAUSE_SECONDS", "79200")))
  if (!is.finite(pause_seconds) || pause_seconds < 60) pause_seconds <- 79200
  process_start <- as.numeric(Sys.time())
  while (next_pos <= n_eval) {
    end_pos <- min(n_eval, next_pos + block_size - 1L)
    ix <- next_pos:end_pos
    # Per-block seeding makes a resumed run reproduce the same posterior draws.
    set.seed(20261223L + as.integer(next_pos))
    draws <- posterior(model, X[ix, , drop = FALSE], Sx[ix], n_draws)
    for (k in seq_along(ix)) {
      i <- ix[[k]]
      L <- log10(draws[[k]])
      if (any(!is.finite(L))) stop("non-finite posterior draws for held-out row ", rows[[i]], " (", id, ")", call. = FALSE)
      med[i, ] <- apply(L, 2L, median)
      s0 <- attr(draws[[k]], "share_outside")
      share_outside[[i]] <- if (is.null(s0)) 0 else as.numeric(s0)
      for (j in seq_len(7L)) {
        x <- L[, j]
        ranks[i, j] <- sum(x < truth[i, j])
        for (q in seq_along(levels)) {
          prob <- c((1 - levels[[q]]) / 2, 1 - (1 - levels[[q]]) / 2)
          limits <- quantile(x, prob, names = FALSE)
          coverage[i, j, q] <- truth[i, j] >= limits[[1L]] && truth[i, j] <= limits[[2L]]
          if (q == 3L) { lo90[i, j] <- limits[[1L]]; hi90[i, j] <- limits[[2L]] }
        }
      }
    }
    next_pos <- end_pos + 1L; blocks_done <- blocks_done + 1L
    cat(id, "posterior draws for", end_pos, "of", n_eval, "networks\n")
    if (blocks_done %% checkpoint_every == 0L || next_pos > n_eval ||
        as.numeric(Sys.time()) - process_start >= pause_seconds) {
      state <- list(model = id, model_md5 = md5, n_eval = n_eval, n_draws = n_draws,
                    block_size = block_size, rows = rows, next_pos = next_pos, blocks_done = blocks_done,
                    med = med, lo90 = lo90, hi90 = hi90, ranks = ranks,
                    coverage = coverage, share_outside = share_outside, done = FALSE)
      save_checkpoint(checkpoint_file, state)
    }
    if (as.numeric(Sys.time()) - process_start >= pause_seconds) {
      cat("Pausing before the Slurm walltime limit; the next job will resume this checkpoint.\n")
      quit(save = "no", status = 75L, runLast = FALSE)
    }
  }
  result <- summary_for(med, lo90, hi90, coverage, ranks, share_outside, id, model, n_draws)
  state <- list(model = id, model_md5 = md5, n_eval = n_eval, n_draws = n_draws,
                block_size = block_size, rows = rows, done = TRUE, result = result)
  save_checkpoint(checkpoint_file, state)
  result
}

results <- lapply(names(models), function(id) run_model(id, models[[id]], files[[id]]))
names(results) <- names(models)
summary_table <- do.call(rbind, lapply(results, `[[`, "summary"))
rank_table <- do.call(rbind, lapply(results, `[[`, "ranks"))
summary_file <- paste0(out_prefix, "_calibration_summary.csv")
rank_file <- paste0(out_prefix, "_calibration_ranks.csv")
rds_file <- paste0(out_prefix, "_calibration.rds")
utils::write.csv(summary_table, summary_file, row.names = FALSE)
utils::write.csv(rank_table, rank_file, row.names = FALSE)
saveRDS(list(dd_type = models$NSF$dd_type, n_networks = n_eval, n_available = n_check,
             n_draws = n_draws, seed_rows = 20261222L, models = lapply(models, function(x) x$info),
             summary = summary_table, ranks = rank_table), rds_file, compress = "xz")
for (id in names(models)) unlink(paste0(out_prefix, "_", id, "_calibration_checkpoint.rds"))
cat("Calibration summary:", summary_file, "\n")
cat("Rank histograms:", rank_file, "\n")
cat("RDS results:", rds_file, "\n")
print(summary_table[summary_table$group == "all", ], row.names = FALSE)
