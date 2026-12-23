#!/usr/bin/env Rscript
# Compare base-R densities with the standardized check points saved by PyTorch.
# Usage: validate_nsf_parity.R MODEL.rds TRAIN_DIR

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("usage: validate_nsf_parity.R MODEL.rds TRAIN_DIR")
model_file <- normalizePath(args[[1L]], mustWork = TRUE)
train_dir <- normalizePath(args[[2L]], mustWork = TRUE)
if (!requireNamespace("BDR", quietly = TRUE)) stop("Install the BDR package version that contains R/bdr_nsf.R")
model <- readRDS(model_file)
if (!identical(model$architecture, "NSF_RQS_COUPLING_V1")) stop("model does not have architecture NSF_RQS_COUPLING_V1")
lp_member <- get("BDR_nn_nsf_logp", envir = asNamespace("BDR"), inherits = FALSE)

member_dirs <- list.files(train_dir, "^member[0-9]+$", full.names = TRUE)
member_dirs <- member_dirs[order(as.integer(sub("member", "", basename(member_dirs))))]
if (length(member_dirs) != length(model$members)) stop("training member folders do not match the saved ensemble")
max_diff <- numeric(length(member_dirs))
for (j in seq_along(member_dirs)) {
  td <- member_dirs[[j]]
  X <- as.matrix(utils::read.table(file.path(td, "test_x.txt"), header = FALSE))
  Z <- as.matrix(utils::read.table(file.path(td, "test_z.txt"), header = FALSE))
  torch_lp <- scan(file.path(td, "test_logp_torch.txt"), what = numeric(), quiet = TRUE)
  r_lp <- lp_member(model$members[[j]], X, Z)
  if (length(torch_lp) != length(r_lp)) stop("PyTorch/R parity files have different row counts for ", basename(td))
  max_diff[[j]] <- max(abs(torch_lp - r_lp))
}
if (any(!is.finite(max_diff)) || max(max_diff) > 5e-3)
  stop("R/PyTorch log-density parity exceeded 0.005: ", format(max(max_diff), digits = 7))
cat("Members checked:", length(member_dirs), "\n")
cat("Maximum R/PyTorch log-density difference:", format(max(max_diff), digits = 8), "\n")

