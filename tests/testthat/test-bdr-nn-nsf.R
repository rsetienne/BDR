# The neural spline flow (NSF) models of BDR_NN (since 1.0.21; tests since 1.0.30).
# A tiny NSF member with random weights is written in the format of models/training/nsf_v1/train_nsf.py (manifest.txt and weights.bin),
# read back, and checked: the spline transformation and its inverse, the log-determinant against a numerical Jacobian, the total mass of the
# density, sampling with one draw, a model file built with BDR_nn_build_nsf_model(), BDR_NN() with it (by object, file and model ID), and
# the lookup of model files (including the names of BDR 1.0.20 and earlier).

ns <- function(f) get(f, envir = asNamespace("BDR"))
withr_options <- function(opts, code) { old <- options(opts); on.exit(options(old)); force(code) }
write_nsf_member <- function(dir, nin = 70L, D = 7L, K = 4L, bound = 3, nflow = 2L, width = 8L, depth = 1L, scale = 0.12, seed = 1) {
  set.seed(seed); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  con <- file(file.path(dir, "weights.bin"), "wb"); rows <- character(0)
  for (fi in seq_len(nflow) - 1L) {
    active <- which((seq_len(D) - 1L) %% 2L == fi %% 2L); npass <- D - length(active)
    sizes <- c(nin + npass, rep(width, depth))
    for (bi in seq_len(depth)) {
      W <- matrix(stats::rnorm(sizes[bi + 1] * sizes[bi], sd = scale), sizes[bi + 1]); b <- stats::rnorm(sizes[bi + 1], sd = scale)
      writeBin(as.numeric(t(W)), con, size = 4); writeBin(b, con, size = 4); rows <- c(rows, sprintf("flow%d_body%d %d %d", fi, bi - 1L, nrow(W), ncol(W)))
    }
    nout <- length(active) * (3L * K - 1L)
    W <- matrix(stats::rnorm(nout * width, sd = scale), nout); b <- stats::rnorm(nout, sd = scale)
    writeBin(as.numeric(t(W)), con, size = 4); writeBin(b, con, size = 4); rows <- c(rows, sprintf("flow%d_head %d %d", fi, nrow(W), ncol(W)))
  }
  close(con)
  writeLines(c("ARCH NSF_RQS_COUPLING_V1", paste("D", D), paste("K", K), paste("BOUND", bound), paste("NINPUT", nin), paste("NFLOW", nflow),
               paste("WIDTH", width), paste("DEPTH", depth), rows), file.path(dir, "manifest.txt"))
  dir
}
nsf_forward <- function(member, X, U) {     # base -> z, with the log-determinant (as in the sampler)
  Z <- U; ld <- numeric(nrow(U))
  for (k in seq_along(member$flows)) { cp <- ns("BDR_nn_nsf_condition")(member, k, X, Z)
    for (j in seq_along(cp$active)) { ii <- cp$active[j]; sp <- ns("BDR_nn_nsf_spline")(Z[, ii], cp$raw[, j, ], member$K, member$bound); Z[, ii] <- sp$value; ld <- ld + sp$logdet } }
  list(Z = Z, ld = ld)
}
nsf_inverse <- function(member, X, Z) {     # z -> base (as in the density)
  U <- Z
  for (k in rev(seq_along(member$flows))) { cp <- ns("BDR_nn_nsf_condition")(member, k, X, U)
    for (j in seq_along(cp$active)) { ii <- cp$active[j]; U[, ii] <- ns("BDR_nn_nsf_spline")(U[, ii], cp$raw[, j, ], member$K, member$bound, inverse = TRUE)$value } }
  U
}

test_that("an NSF member is read back with its layout, and the spline flow is a proper invertible transformation", {
  d <- write_nsf_member(file.path(tempfile("nsf_"), "member0"))
  m <- ns("BDR_nn_read_nsf_member")(d)
  expect_identical(c(m$D, m$K, m$ninput, length(m$flows)), c(7L, 4L, 70L, 2L)); expect_identical(m$bound, 3)
  expect_identical(dim(m$flows[[1]]$body[[1]]$W), c(8L, 73L)); expect_identical(dim(m$flows[[1]]$head$W), c(44L, 8L))   # 4 active, 3 passive
  expect_identical(dim(m$flows[[2]]$body[[1]]$W), c(8L, 74L)); expect_identical(dim(m$flows[[2]]$head$W), c(33L, 8L))   # 3 active, 4 passive
  set.seed(2); n <- 400; X <- matrix(stats::rnorm(n * 70), n); U <- matrix(stats::rnorm(n * 7, sd = 1.3), n)
  f <- nsf_forward(m, X, U)
  expect_lt(max(abs(nsf_inverse(m, X, f$Z) - U)), 1e-9)                                                        # the inverse undoes the transformation
  expect_lt(max(abs(ns("BDR_nn_nsf_logp")(m, X, f$Z) - (rowSums(stats::dnorm(U, log = TRUE)) - f$ld))), 1e-9)   # change of variables
  expect_true(any(abs(U) > 3)); out <- abs(U) > 3
  # outside [-bound, bound] a coordinate is not changed by its own spline (the tails are the identity)
  sp <- ns("BDR_nn_nsf_spline")(c(-5, 4, 0.5), matrix(stats::rnorm(3 * 11), 3), 4, 3)
  expect_identical(sp$value[1:2], c(-5, 4)); expect_identical(sp$logdet[1:2], c(0, 0)); expect_true(sp$value[3] != 0.5)
  # log-determinant against a numerical Jacobian of the whole transformation
  for (r in 1:3) {
    h <- 1e-5
    J <- sapply(1:7, function(cc) { up <- U[r, ]; dn <- U[r, ]; up[cc] <- up[cc] + h; dn[cc] <- dn[cc] - h
      (nsf_forward(m, X[c(r, r), ], rbind(up, up))$Z[1, ] - nsf_forward(m, X[c(r, r), ], rbind(dn, dn))$Z[1, ]) / (2 * h) })
    expect_equal(log(abs(det(J))), f$ld[r], tolerance = 1e-6)
  }
})

test_that("the NSF density has total mass 1, and one draw has the shape of a draw", {
  d <- write_nsf_member(file.path(tempfile("nsf_"), "member0"), seed = 3)
  m <- ns("BDR_nn_read_nsf_member")(d)
  set.seed(4); x <- stats::rnorm(70)
  z <- ns("BDR_nn_nsf_sample_member")(m, x, 3000); expect_identical(dim(z), c(3000L, 7L)); expect_true(all(is.finite(z)))
  mu <- colMeans(z); S <- 4 * stats::cov(z); L <- chol(S); N <- 40000
  P <- matrix(stats::rnorm(N * 7), N) %*% L + rep(mu, each = N)
  lq <- ns("BDR_nn_nsf_logp")(m, matrix(rep(x, each = N), N), P)
  Pc <- P - rep(mu, each = N); lprop <- -0.5 * rowSums((Pc %*% chol2inv(L)) * Pc) - 0.5 * determinant(S)$modulus[1] - 3.5 * log(2 * pi)
  w <- exp(lq - lprop); expect_lt(abs(mean(w) - 1), 5 * stats::sd(w) / sqrt(N) + 0.01)                        # importance sampling estimate of the total mass
  z1 <- ns("BDR_nn_nsf_sample_member")(m, x, 1); expect_identical(dim(z1), c(1L, 7L)); expect_true(all(is.finite(z1)))
  fw <- list(ns("BDR_nn_forward")(m, matrix(x, 1)), ns("BDR_nn_forward")(m, matrix(x, 1)))                        # the dispatch: two members, few draws
  for (nd in c(1L, 2L, 5L)) expect_identical(dim(ns("BDR_nn_sample_i")(fw, 1, nd)), c(nd, 7L))
  X2 <- matrix(rep(x, each = 2), 2); Z2 <- z[1:2, ]
  expect_identical(ns("BDR_nn_logp")(m, X2, Z2), ns("BDR_nn_nsf_logp")(m, X2, Z2))
})

make_net <- function(seed) { set.seed(seed)
  for (i in 1:50) { s <- BDR_sim_tes(c(10, 30, 1, 3, 0.05, 0.05, 40), age = 1.7, soc = 2, dd_type = "species", maxtries = 1000); if (s$status == "ok" && s$n_extant >= 8) return(s$tes) }
  stop("no network") }

test_that("an NSF model file is built, used by BDR_NN by object, by file and by model ID, and refused for the other dd_type", {
  td <- tempfile("nsf_model_"); for (k in 0:1) write_nsf_member(file.path(td, paste0("member", k)), seed = 10 + k)
  pr <- BDR_nn_lognormal_prior()
  writeBin(numeric(70), file.path(td, "x_mean.bin"), size = 4); writeBin(rep(1, 70), file.path(td, "x_sd.bin"), size = 4)
  writeBin(pr$meanlog, file.path(td, "z_mean.bin"), size = 4); writeBin(pr$sdlog, file.path(td, "z_sd.bin"), size = 4)
  ref <- cbind(t(vapply(1:30, function(i) BDR_nn_features(make_net(200 + i)), numeric(69))), c(rep(0, 20), log(1 / seq(0.95, 0.5, length.out = 10))))
  d <- tempfile("bdr_models_"); dir.create(d); f <- file.path(d, "BDR_NN_NSF_species_v2.rds")      # the registered name, so that model = "NSF_species" finds it
  model <- ns("BDR_nn_build_nsf_model")(td, "species", ref, info = list(note = "toy"), file = f, prior = pr)
  expect_true(ns("BDR_nn_is_nsf")(model)); expect_length(model$members, 2L); expect_identical(model$feature_names[70], "log_missing_ratio")
  expect_true(file.exists(f)); expect_false(is.null(model$sampling))
  net <- make_net(301)
  r1 <- BDR_NN(net, "species", model = model, n_draws = 300, seed = 5, check = FALSE)
  expect_identical(r1$model_family, "NSF"); expect_identical(r1$n_members, 2L)
  expect_identical(dim(r1$draws), c(300L, 9L)); expect_true(all(is.finite(r1$draws)))
  expect_true(all(r1$draws[, "K"] >= r1$tips - 1 - 1e-9))                                                        # the lower edge of K
  expect_output(print(r1), "neural spline flow \\(NSF\\), ensemble of 2 networks")
  r2 <- BDR_NN(net, "species", model = f, n_draws = 300, seed = 5, check = FALSE); expect_identical(r1$draws, r2$draws)
  r3 <- withr_options(list(BDR.model_dir = d), BDR_NN(net, "species", model = "NSF_species", n_draws = 300, seed = 5, check = FALSE)); expect_identical(r1$draws, r3$draws)
  r4 <- BDR_NN(net, "species", model = model, n_draws = 50, seed = 5, check = FALSE, missnumspec = 3)              # 70 inputs: missing species are allowed
  expect_equal(r4$missnumspec, 3); expect_true(all(r4$draws[, "K"] >= r4$n_extant - 1 - 1e-9))
  expect_error(BDR_NN(net, "population", model = model, n_draws = 10, check = FALSE), "trained for dd_type = 'species'")
  e <- tempfile("bdr_empty_"); dir.create(e)
  expect_error(withr_options(list(BDR.model_dir = e), BDR_NN(net, "species", model = "NSF_species", n_draws = 10)), "is not downloaded")
  # since 1.0.31 an implicit call takes the NSF file (the default), without a note
  expect_silent(r5 <- withr_options(list(BDR.model_dir = d), BDR_NN(net, "species", n_draws = 300, seed = 5, check = FALSE)))
  expect_identical(r5$model_family, "NSF"); expect_identical(r1$draws, r5$draws)
})

test_that("the files of BDR 1.0.20 and earlier (BDR_NN_<dd_type>_v<n>.rds, the same bytes as the GM files) are found", {
  d <- tempfile("bdr_legacy_"); dir.create(d)
  writeLines("x", file.path(d, "BDR_NN_species_v3.rds")); writeLines("x", file.path(d, "BDR_NN_species_v4.rds")); writeLines("x", file.path(d, "BDR_NN_population_v4.rds"))
  expect_identical(basename(BDR_nn_find_model("species", d)), "BDR_NN_species_v4.rds")
  expect_identical(basename(ns("BDR_nn_find_named_model")("GM_population", d)), "BDR_NN_population_v4.rds")
  writeLines("x", file.path(d, "BDR_NN_GM_species_v4.rds"))                                                      # both names of the same version: the GM name
  expect_identical(basename(BDR_nn_find_model("species", d)), "BDR_NN_GM_species_v4.rds")
  writeLines("x", file.path(d, "BDR_NN_NSF_species_v2.rds"))                                                     # since 1.0.31 an NSF file is taken first
  expect_identical(basename(BDR_nn_find_model("species", d)), "BDR_NN_NSF_species_v2.rds")
  expect_identical(basename(BDR_nn_find_model("population", d)), "BDR_NN_population_v4.rds")
  expect_identical(ns("BDR_nn_find_named_model")("NSF_population", d), "")
})
