#!/usr/bin/env Rscript
# Held-out log-density check using the same base-R inference used by BDR_NN.
# Usage: Rscript validate_nsf.R MODEL.rds DATA_DIR [N=5000] [GM_MODEL.rds]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 4L) stop("usage: validate_nsf.R MODEL.rds DATA_DIR [N=5000] [GM_MODEL.rds]")
model_file <- normalizePath(args[[1L]], mustWork = TRUE)
data_dir <- normalizePath(args[[2L]], mustWork = TRUE)
n_want <- if (length(args) >= 3L) as.integer(args[[3L]]) else 5000L
gm_model_file <- if (length(args) == 4L) normalizePath(args[[4L]], mustWork = TRUE) else NULL
if (is.na(n_want) || n_want < 1L) stop("N must be a positive whole number")
if (!requireNamespace("BDR", quietly = TRUE)) stop("Install the BDR package version that contains R/bdr_nsf.R")

model <- readRDS(model_file)
if (!identical(model$architecture, "NSF_RQS_COUPLING_V1")) stop("model does not have architecture NSF_RQS_COUPLING_V1")
lp_member <- get("BDR_nn_nsf_logp", envir = asNamespace("BDR"), inherits = FALSE)

dims <- scan(file.path(data_dir, "dims.txt"), what = integer(), quiet = TRUE)
n_all <- dims[[1L]]; p <- dims[[2L]]; d <- dims[[3L]]; n_pool <- dims[[4L]]
n_check <- n_all - n_pool
if (p != length(model$x_mean) || d != length(model$z_mean) || n_check < 1L)
  stop("data dimensions do not match model or there is no held-out set")
n <- min(n_want, n_check)
read_check <- function(path, n_pool, n_check, ncol) {
  con <- base::file(path, "rb"); on.exit(close(con))
  seek(con, where = as.double(n_pool) * ncol * 4, origin = "start")
  n <- as.integer(n_check * ncol)
  x <- readBin(con, what = "numeric", n = n, size = 4, endian = "little")
  if (length(x) != n) stop("could not read held-out rows from ", path)
  matrix(x, ncol = ncol, byrow = TRUE)
}
Xcheck <- read_check(file.path(data_dir, "X.bin"), n_pool, n_check, p)
Zcheck <- read_check(file.path(data_dir, "Z.bin"), n_pool, n_check, d)
set.seed(20261219)
rows <- sample.int(n_check, n)
X <- Xcheck[rows, , drop = FALSE]
Z <- Zcheck[rows, , drop = FALSE]
Xs <- sweep(sweep(X, 2, model$x_mean), 2, model$x_sd, "/")
Zs <- sweep(sweep(Z, 2, model$z_mean), 2, model$z_sd, "/")
lp <- do.call(cbind, lapply(model$members, function(m) lp_member(m, Xs, Zs)))
mx <- apply(lp, 1, max)
log_q_standardized <- mx + log(rowSums(exp(lp - mx))) - log(ncol(lp))
nll <- -mean(log_q_standardized) + sum(log(model$z_sd))
if (any(!is.finite(lp)) || !is.finite(nll)) stop("non-finite density detected")
gm_nll <- NULL
if (!is.null(gm_model_file)) {
  gm <- readRDS(gm_model_file)
  if (!identical(gm$dd_type, model$dd_type)) stop("GM and NSF models have different dd_type values")
  gm_logp_member <- get("BDR_nn_logp", envir = asNamespace("BDR"), inherits = FALSE)
  Xsgm <- sweep(sweep(X, 2, gm$x_mean), 2, gm$x_sd, "/")
  Zsgm <- sweep(sweep(Z, 2, gm$z_mean), 2, gm$z_sd, "/")
  lp_gm <- do.call(cbind, lapply(gm$members, function(m) gm_logp_member(m, Xsgm, Zsgm)))
  mx_gm <- apply(lp_gm, 1, max)
  log_q_gm <- mx_gm + log(rowSums(exp(lp_gm - mx_gm))) - log(ncol(lp_gm))
  gm_nll <- -mean(log_q_gm) + sum(log(gm$z_sd))
  if (!is.finite(gm_nll)) stop("GM comparison produced a non-finite density")
}
cat("Held-out rows:", n, "\n")
cat("Members:", ncol(lp), "\n")
cat("Mean held-out negative log density (natural z scale):", format(nll, digits = 8), "\n")
if (!is.null(gm_nll)) {
  cat("GM held-out negative log density (same rows):", format(gm_nll, digits = 8), "\n")
  cat("NSF minus GM held-out loss:", format(nll - gm_nll, digits = 8), "\n")
}
cat("RDS bytes:", file.info(model_file)$size, "\n")
cat("RDS MD5:", unname(tools::md5sum(model_file)), "\n")

