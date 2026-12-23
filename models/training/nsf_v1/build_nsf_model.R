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

# The v4 dims file is: n_all, n_inputs, n_targets, n_pool. Rows 1..n_pool are the
# training rows, rows n_pool+1..n_all are held out (the check networks).
# The reference for BDR's warnings about the input (the range of each input and
# the Mahalanobis distance) is the first 500,000 TRAINING rows, as for the GM v4
# models (models/training/v4/validate_prod.R). The NSF and GM v4 models have the
# same input scaling (x_mean, x_sd), so they get exactly the same reference.
# (The first NSF files, v1, built by the first version of this script, used 20,000
# rows drawn from the held-out rows; with so few rows the observed range of each input
# is narrower than that of the training data, so BDR_NN warned "outside the range" more
# often. BDR_NN_NSF_<dd>_v2.rds has the same networks with the reference of this version
# of the script; v1 was removed in BDR 1.0.32.)
dims <- scan(file.path(data_dir, "dims.txt"), what = integer(), quiet = TRUE)
if (length(dims) < 4L) stop("dims.txt must contain n_all n_inputs n_targets n_pool")
n_all <- dims[[1L]]; n_inputs <- dims[[2L]]; n_pool <- dims[[4L]]
if (n_inputs != 70L || n_pool < 1L) stop("expected v4 data with 70 inputs and at least one training row")
n_ref <- min(500000L, n_pool)

con <- file(file.path(data_dir, "X.bin"), open = "rb")
N <- as.integer(n_ref * n_inputs)
x <- readBin(con, what = "numeric", n = N, size = 4, endian = "little")
close(con)
if (length(x) != N) stop("could not read the first ", n_ref, " training rows of X.bin")
ref <- matrix(x, ncol = n_inputs, byrow = TRUE)

model <- build_model(
  dir = train_dir,
  dd_type = dd_type,
  ref = ref,
  info = list(architecture = "NSF_RQS_COUPLING_V1", data_version = "v4", n_reference = nrow(ref),
              reference = "the first 500,000 training rows of X.bin (as for GM v4)"),
  prior = make_prior(),
  file = out_file
)
cat("Built:", normalizePath(out_file, mustWork = TRUE), "\n")
cat("Architecture:", model$architecture, "\n")
cat("Inputs:", length(model$x_mean), "\n")
cat("Members:", length(model$members), "\n")
cat("Bytes:", file.info(out_file)$size, "\n")
cat("MD5:", unname(tools::md5sum(out_file)), "\n")

