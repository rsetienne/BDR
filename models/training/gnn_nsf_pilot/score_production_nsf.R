#!/usr/bin/env Rscript
# Score the current package NSF v2 model on the pilot's fresh test networks.
# Usage: Rscript score_production_nsf.R <model.rds> <pilot_data_dir> <out.csv> [draws]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L || length(args) > 4L) stop("expected: model.rds pilot_data_dir out.csv [draws]", call. = FALSE)
model_file <- normalizePath(args[[1L]], mustWork = TRUE)
data_dir <- normalizePath(args[[2L]], mustWork = TRUE)
out_file <- args[[3L]]
n_draws <- if (length(args) == 4L) as.integer(args[[4L]]) else 200L
if (is.na(n_draws) || n_draws < 20L) stop("draws must be at least 20", call. = FALSE)

suppressPackageStartupMessages(library(BDR))
if (utils::packageVersion("BDR") < "1.1.1") stop("production NSF scoring needs BDR 1.1.1 or later", call. = FALSE)
ns <- asNamespace("BDR")
if (!exists("BDR_nn_nsf_logp", envir = ns, inherits = FALSE) || !exists("BDR_nn_posterior", envir = ns, inherits = FALSE))
  stop("the installed BDR package does not expose the NSF scoring functions", call. = FALSE)
model <- readRDS(model_file)
if (!inherits(model, "bdr_nn_model") || !identical(model$architecture, "NSF_RQS_COUPLING_V1"))
  stop("model file is not a package NSF model: ", model_file, call. = FALSE)
dims <- scan(file.path(data_dir, "dims.txt"), what = integer(), quiet = TRUE)
if (length(dims) != 4L || dims[[2L]] != 70L || dims[[3L]] != 7L) stop("unexpected pilot dims.txt", call. = FALSE)
n_all <- dims[[1L]]; n_pool <- dims[[4L]]; nin <- dims[[2L]]; d <- dims[[3L]]
con <- file(file.path(data_dir, "X.bin"), "rb")
X <- matrix(readBin(con, "numeric", n_all * nin, size = 4L, endian = "little"), n_all, nin, byrow = TRUE); close(con)
con <- file(file.path(data_dir, "Z.bin"), "rb")
Z <- matrix(readBin(con, "numeric", n_all * d, size = 4L, endian = "little"), n_all, d, byrow = TRUE); close(con)
meta <- utils::read.delim(file.path(data_dir, "meta.tsv"), stringsAsFactors = FALSE)
ii <- seq.int(n_pool + 1L, n_all)
Xt <- X[ii, , drop = FALSE]; Zt <- Z[ii, , drop = FALSE]; extant <- as.integer(meta$extant[ii])
colnames(Zt) <- c("rate1", "rate2", "mu", "mu_s", "eta_tilde_h", "eta_tilde_i", "K")
if (length(extant) != nrow(Xt) || any(!is.finite(Xt)) || any(!is.finite(Zt))) stop("invalid test rows", call. = FALSE)

Xs <- sweep(sweep(Xt, 2L, model$x_mean, "-"), 2L, model$x_sd, "/")
Zs <- sweep(sweep(Zt, 2L, model$z_mean, "-"), 2L, model$z_sd, "/")
member_lp <- vapply(model$members, function(member) BDR:::BDR_nn_nsf_logp(member, Xs, Zs), numeric(nrow(Xs)))
mx <- apply(member_lp, 1L, max)
logq <- mx + log(rowMeans(exp(member_lp - mx))) - sum(log(model$z_sd))
nll <- -logq

draws <- BDR:::BDR_nn_posterior(model, Xt, extant, n_draws = n_draws)
coverage <- numeric(d); bias <- numeric(d); ranks <- matrix(0L, d, 10L)
for (i in seq_along(draws)) {
  zdraw <- log(draws[[i]])
  truth <- Zt[i, ]
  q <- apply(zdraw, 2L, stats::quantile, probs = c(0.05, 0.95), names = FALSE)
  coverage <- coverage + (truth >= q[1L, ] & truth <= q[2L, ])
  bias <- bias + apply(zdraw, 2L, stats::median) - truth
  r <- colSums(zdraw < matrix(truth, nrow(zdraw), d, byrow = TRUE))
  bin <- pmin(10L, floor(r * 10 / (n_draws + 1L)) + 1L)
  for (j in seq_len(d)) ranks[j, bin[j]] <- ranks[j, bin[j]] + 1L
  if (i %% 1000L == 0L) message("scored production NSF draws for ", i, "/", length(draws), " networks")
}
result <- data.frame(parameter = colnames(Zt), coverage_90 = coverage / nrow(Zt),
                     median_bias_log = bias / nrow(Zt), stringsAsFactors = FALSE)
utils::write.csv(result, out_file, row.names = FALSE)
nll_file <- sub("\\.csv$", "_nll.csv", out_file)
if (identical(nll_file, out_file)) nll_file <- paste0(out_file, "_nll.csv")
utils::write.csv(data.frame(network = seq_along(nll), nll_natural_z = nll), nll_file, row.names = FALSE)
rank_file <- sub("\\.csv$", "_ranks.csv", out_file)
if (identical(rank_file, out_file)) rank_file <- paste0(out_file, "_ranks.csv")
rank_df <- data.frame(parameter = colnames(Zt), ranks, check.names = FALSE)
names(rank_df)[-1L] <- paste0("bin", 1:10)
utils::write.csv(rank_df, rank_file, row.names = FALSE)
cat("Production NSF v2\n")
cat("Held-out networks:", nrow(Zt), "\n")
cat("Mean held-out negative log density (natural z scale):", sprintf("%.8f", mean(nll)), "\n")
cat("NLL standard error:", sprintf("%.8f", stats::sd(nll) / sqrt(length(nll))), "\n")
cat("Coverage and median bias:", normalizePath(out_file, mustWork = FALSE), "\n")
cat("Rank counts:", normalizePath(rank_file, mustWork = FALSE), "\n")
cat("Per-network NLL:", normalizePath(nll_file, mustWork = FALSE), "\n")
