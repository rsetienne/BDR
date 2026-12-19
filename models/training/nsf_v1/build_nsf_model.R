#!/usr/bin/env Rscript
# Build a package-compatible .rds after all NSF ensemble members finish.
# Usage: Rscript build_nsf_model.R species|population DATA_DIR TRAIN_DIR OUTPUT.rds

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("usage: build_nsf_model.R species|population DATA_DIR TRAIN_DIR OUTPUT.rds")
dd_type <- args[[1L]]
if (!dd_type %in% c("species", "population")) stop("dd_type must be species or population")
data_dir <- normalizePath(args[[2L]], mustWork = TRUE)
train_dir <- normalizePath(args[[3L]], mustWork = TRUE)
out_file <- args[[4L]]

if (!requireNamespace("BDR", quietly = TRUE)) stop("Install the BDR package version that contains R/bdr_nsf.R before building the model")
build_model <- get("BDR_nn_build_nsf_model", envir = asNamespace("BDR"), inherits = FALSE)
make_prior <- get("BDR_nn_lognormal_prior", envir = asNamespace("BDR"), inherits = FALSE)

# The v4 dims file is: n_all, n_inputs, n_targets, n_pool. Rows n_pool+1..n_all
# are held out from training and give an independent reference sample for BDR's
# input-range checks.
dims <- scan(file.path(data_dir, "dims.txt"), what = integer(), quiet = TRUE)
if (length(dims) < 4L) stop("dims.txt must contain n_all n_inputs n_targets n_pool")
n_all <- dims[[1L]]; n_inputs <- dims[[2L]]; n_pool <- dims[[4L]]
n_check <- n_all - n_pool
if (n_inputs != 70L || n_check < 1L) stop("expected v4 data with 70 inputs and at least one held-out row")

con <- file(file.path(data_dir, "X.bin"), open = "rb")
seek(con, where = as.double(n_pool) * n_inputs * 4, origin = "start")
N <- as.integer(n_check * n_inputs)
x <- readBin(con, what = "numeric", n = N, size = 4, endian = "little")
close(con)
if (length(x) != N) stop("could not read all held-out X rows")
X <- matrix(x, ncol = n_inputs, byrow = TRUE)
set.seed(20261218)
ref <- X[sample.int(nrow(X), min(20000L, nrow(X))), , drop = FALSE]

model <- build_model(
  dir = train_dir,
  dd_type = dd_type,
  ref = ref,
  info = list(architecture = "NSF_RQS_COUPLING_V1", data_version = "v4", n_reference = nrow(ref)),
  prior = make_prior(),
  file = out_file
)
cat("Built:", normalizePath(out_file, mustWork = TRUE), "\n")
cat("Architecture:", model$architecture, "\n")
cat("Inputs:", length(model$x_mean), "\n")
cat("Members:", length(model$members), "\n")
cat("Bytes:", file.info(out_file)$size, "\n")
cat("MD5:", unname(tools::md5sum(out_file)), "\n")

