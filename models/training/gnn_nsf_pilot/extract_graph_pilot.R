#!/usr/bin/env Rscript
# Regenerate graph objects for a small, reproducible pilot from the v4 pool seeds.
# The v4 pool files contain seeds/parameters/features, not the original graph objects.
# This script replays selected accepted rows, verifies their 70 features, and writes
# compact little-endian arrays for the PyTorch GNN+NSF trainer.
#
# Usage:
# Rscript extract_graph_pilot.R <species|population> <v4_dir> <out_dir> <n_train> <n_test> <test_seed_base>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) stop("expected: dd_type v4_dir out_dir n_train n_test test_seed_base", call. = FALSE)
dd <- args[[1L]]
if (!dd %in% c("species", "population")) stop("dd_type must be species or population", call. = FALSE)
v4_dir <- normalizePath(args[[2L]], mustWork = TRUE)
out_dir <- normalizePath(args[[3L]], mustWork = FALSE)
n_train <- as.integer(args[[4L]])
n_test <- as.integer(args[[5L]])
seed_base <- as.double(args[[6L]])
if (is.na(n_train) || n_train < 1L || is.na(n_test) || n_test < 1L) stop("n_train and n_test must be positive integers", call. = FALSE)
if (!is.finite(seed_base) || seed_base < 1 || seed_base + 500000 >= 2147483647) stop("test seed base must leave 500,000 seeds below 2^31-1", call. = FALSE)
if (dir.exists(out_dir) && length(list.files(out_dir, all.files = TRUE, no.. = TRUE)))
  stop("output directory is not empty; use a new pilot data directory after checking any partial output", call. = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(BDR))
if (utils::packageVersion("BDR") < "1.0.19") stop("BDR 1.0.19 or later is required", call. = FALSE)
source(file.path(v4_dir, "prior_def.R"))

pool_dir <- file.path(v4_dir, "run", "pools")
train_file <- file.path(pool_dir, sprintf("pool_%s_000.rds", dd))
if (!file.exists(train_file)) stop("missing v4 training pool: ", train_file, call. = FALSE)
train_res <- readRDS(train_file)
if (!identical(train_res$dd, dd) || !identical(train_res$version, 4L)) stop("unexpected training pool contents: ", train_file, call. = FALSE)
M <- train_res$M
if (nrow(M) < n_train) stop("training pool has only ", nrow(M), " rows; requested ", n_train, call. = FALSE)

meta_cols <- c("seed", "fraction", prior_par, "tips", "extant", "nh", "nhv", "ni", "niv", "nret")
feature_cols <- c(BDR:::BDR_nn_feature_names(), "log_missing_ratio")
if (!all(c(meta_cols, feature_cols) %in% colnames(M))) stop("v4 pool is missing required columns", call. = FALSE)

node_types <- c("root", "subdivision", "extinct", "attachment", "hybridization", "introgression", "tip", "unsampled", "missing")
node_con <- file(file.path(out_dir, "nodes.f32"), "wb")
edge_con <- file(file.path(out_dir, "edges.i32"), "wb")
edge_attr_con <- file(file.path(out_dir, "edge_attr.f32"), "wb")
x_con <- file(file.path(out_dir, "X.bin"), "wb")
z_con <- file(file.path(out_dir, "Z.bin"), "wb")

node_ptr <- integer(n_train + n_test + 1L)
edge_ptr <- integer(n_train + n_test + 1L)
node_total <- 0
edge_total <- 0
n_written <- 0L
x_buf <- list(); z_buf <- list(); graph_buf <- list(); meta_buf <- list()
chunk_size <- 256L

make_graph <- function(net) {
  nodes <- net$nodes; edges <- net$edges
  if (!is.finite(net$age) || net$age <= 0) stop("network has invalid crown age", call. = FALSE)
  ti <- match(nodes$type, node_types)
  if (anyNA(ti)) stop("unknown graph node type: ", paste(unique(nodes$type[is.na(ti)]), collapse = ", "), call. = FALSE)
  nf <- matrix(0, nrow(nodes), 1L + length(node_types))
  nf[, 1L] <- nodes$age / net$age
  nf[cbind(seq_len(nrow(nodes)), ti + 1L)] <- 1
  if (any(!is.finite(nf))) stop("non-finite node feature", call. = FALSE)
  src <- match(edges$from, nodes$id) - 1L
  dst <- match(edges$to, nodes$id) - 1L
  if (anyNA(src) || anyNA(dst)) stop("edge endpoint not found in node table", call. = FALSE)
  eidx <- cbind(as.integer(src), as.integer(dst))
  elen <- as.numeric(edges$length) / net$age
  retic <- as.numeric(!is.na(edges$reticulate) & edges$reticulate)
  ef <- cbind(elen, retic)
  if (any(!is.finite(ef))) stop("non-finite edge feature", call. = FALSE)
  list(nodes = nf, edges = eidx, edge_attr = ef)
}

flush_chunk <- function() {
  if (!length(graph_buf)) return(invisible(NULL))
  X <- do.call(rbind, x_buf); Z <- do.call(rbind, z_buf)
  writeBin(as.numeric(t(X)), x_con, size = 4L, endian = "little")
  writeBin(as.numeric(t(Z)), z_con, size = 4L, endian = "little")
  node_chunks <- vector("list", length(graph_buf)); edge_chunks <- vector("list", length(graph_buf)); attr_chunks <- vector("list", length(graph_buf))
  for (j in seq_along(graph_buf)) {
    g <- graph_buf[[j]]
    node_chunks[[j]] <- g$nodes
    if (nrow(g$edges)) edge_chunks[[j]] <- sweep(g$edges, 2L, node_total, "+") else edge_chunks[[j]] <- matrix(integer(), ncol = 2L)
    attr_chunks[[j]] <- g$edge_attr
    node_total <<- node_total + nrow(g$nodes)
    edge_total <<- edge_total + nrow(g$edges)
    n_written <<- n_written + 1L
    if (node_total > .Machine$integer.max || edge_total > .Machine$integer.max) stop("pilot graph data exceed int32 pointer capacity", call. = FALSE)
    node_ptr[[n_written + 1L]] <<- as.integer(node_total)
    edge_ptr[[n_written + 1L]] <<- as.integer(edge_total)
  }
  nodes_mat <- do.call(rbind, node_chunks)
  edges_mat <- do.call(rbind, edge_chunks)
  attrs_mat <- do.call(rbind, attr_chunks)
  writeBin(as.numeric(t(nodes_mat)), node_con, size = 4L, endian = "little")
  if (nrow(edges_mat)) writeBin(as.integer(t(edges_mat)), edge_con, size = 4L, endian = "little")
  if (nrow(attrs_mat)) writeBin(as.numeric(t(attrs_mat)), edge_attr_con, size = 4L, endian = "little")
  x_buf <<- list(); z_buf <<- list(); graph_buf <<- list()
  invisible(NULL)
}

append_graph <- function(x, p, net, split, seed, fraction, extant) {
  if (n_written + length(graph_buf) >= n_train + n_test) stop("too many graphs", call. = FALSE)
  g <- make_graph(net)
  x_buf[[length(x_buf) + 1L]] <<- as.numeric(x)
  z_buf[[length(z_buf) + 1L]] <<- log(as.numeric(p))
  graph_buf[[length(graph_buf) + 1L]] <<- g
  meta_buf[[length(meta_buf) + 1L]] <<- c(split = split, seed = seed, fraction = fraction,
      setNames(as.numeric(p), prior_par), tips = sum(net$nodes$type == "tip"), extant = extant)
  if (length(graph_buf) >= chunk_size) flush_chunk()
  invisible(NULL)
}

# Replay accepted v4 rows. This checks the saved seed and prior draws before
# regenerating the network, then verifies the resulting feature vector.
replayed <- 0L
for (i in seq_len(n_train)) {
  seed <- as.integer(M[i, "seed"])
  set.seed(seed)
  p <- exp(stats::rnorm(7L, prior_meanlog, prior_sdlog)); names(p) <- prior_par
  fraction <- if (stats::runif(1L) < P_COMPLETE) 1 else stats::runif(1L, F_MIN, 1)
  p_saved <- as.numeric(M[i, prior_par]); fraction_saved <- as.numeric(M[i, "fraction"])
  if (!isTRUE(all.equal(unname(p), p_saved, tolerance = 1e-12)) || abs(fraction - fraction_saved) > 1e-12)
    stop("saved v4 seed does not reproduce its prior draw at row ", i, " seed ", seed, call. = FALSE)
  pars <- c(p[1:4], p[5] / p[7], p[6] / p[7], p[7])
  s <- BDR:::BDR_sim_tes(pars, age = 1, soc = 2, dd_type = dd, maxtries = 1e5, time_limit = 60,
                         max_species = MAX_SPECIES, sampling_fraction = fraction)
  if (!identical(s$status, "ok")) stop("replay failed at saved seed ", seed, ": ", s$status, call. = FALSE)
  fx <- c(BDR::BDR_nn_features(s$tes), log(s$n_extant / s$n_sampled))
  saved_x <- as.numeric(M[i, feature_cols])
  if (length(fx) != 70L || max(abs(fx - saved_x)) > 1e-8)
    stop("replayed graph does not match the saved v4 features at row ", i, " seed ", seed, call. = FALSE)
  append_graph(saved_x, p, s$tes, "train", seed, fraction, s$n_extant)
  replayed <- replayed + 1L
  if (replayed %% 5000L == 0L) message(dd, ": replayed training graph ", replayed, "/", n_train)
}
rm(M, train_res); invisible(gc())

# Fresh independent test simulations use seeds above the documented v4/check
# seed ranges. Rejections are skipped using the same acceptance rules as v4.
accepted <- 0L; attempt <- 0L; max_attempts <- 500000L
while (accepted < n_test && attempt < max_attempts) {
  attempt <- attempt + 1L
  seed <- as.integer(seed_base + attempt)
  set.seed(seed)
  p <- exp(stats::rnorm(7L, prior_meanlog, prior_sdlog)); names(p) <- prior_par
  fraction <- if (stats::runif(1L) < P_COMPLETE) 1 else stats::runif(1L, F_MIN, 1)
  pars <- c(p[1:4], p[5] / p[7], p[6] / p[7], p[7])
  s <- BDR:::BDR_sim_tes(pars, age = 1, soc = 2, dd_type = dd, maxtries = 1e5, time_limit = 60,
                         max_species = MAX_SPECIES, sampling_fraction = fraction)
  if (!identical(s$status, "ok") || s$n_sampled < MIN_TIPS || s$n_sampled > MAX_TIPS) next
  fx <- c(BDR::BDR_nn_features(s$tes), log(s$n_extant / s$n_sampled))
  append_graph(fx, p, s$tes, "test", seed, fraction, s$n_extant)
  accepted <- accepted + 1L
  if (accepted %% 1000L == 0L) message(dd, ": simulated held-out graph ", accepted, "/", n_test)
}
if (accepted != n_test) stop("could not generate requested held-out graphs within 500,000 seeds", call. = FALSE)
flush_chunk()

if (n_written != n_train + n_test) stop("internal row count mismatch", call. = FALSE)
close(node_con); close(edge_con); close(edge_attr_con); close(x_con); close(z_con)
writeBin(node_ptr, file.path(out_dir, "node_ptr.i32"), size = 4L, endian = "little")
writeBin(edge_ptr, file.path(out_dir, "edge_ptr.i32"), size = 4L, endian = "little")
meta <- as.data.frame(do.call(rbind, meta_buf), stringsAsFactors = FALSE)
utils::write.table(meta, file.path(out_dir, "meta.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(sprintf("%d 70 7 %d", n_written, n_train), file.path(out_dir, "dims.txt"))
writeLines(sprintf("%d 10 2 %d %d", n_written, node_total, edge_total), file.path(out_dir, "graph_dims.txt"))
writeLines(c(paste("dd_type", dd), paste("train", n_train), paste("test", n_test), paste("test_seed_base", seed_base),
             paste("feature_replay_verified", replayed), paste("nodes", node_total), paste("edges", edge_total)),
           file.path(out_dir, "DONE.txt"))
message("Pilot graph data complete: ", out_dir, " (", n_train, " train; ", n_test, " fresh test)")
