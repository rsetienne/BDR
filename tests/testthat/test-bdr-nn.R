# BDR_NN: the summary numbers, the transformation of the parameters, the base-R forward pass against PyTorch, and the whole function with a tiny toy model
# (tests/testthat/nn_toy: 2 members, 16 units, trained for 3 passes on 200 networks: it is useless as an estimator but exercises every step).

make_net <- function(seed, dd = "species", pars = c(10, 30, 1, 3, 0.05, 0.05, 40)) {
  set.seed(seed)
  for (i in 1:50) { s <- BDR_sim_tes(pars, age = 1.7, soc = 2, dd_type = dd, maxtries = 1000); if (s$status == "ok" && s$n_extant >= 8) return(s$tes) }
  stop("no network")
}

test_that("the 69 summary numbers are finite, scale-free and complete", {
  for (dd in c("species", "population")) for (seed in 1:6) {
    net <- make_net(seed, dd, if (seed %% 2) c(10, 30, 1, 3, 0.05, 0.05, 40) else c(30, 200, 1, 5, 0.3, 0.3, 80))
    f <- BDR_nn_features(net)
    expect_length(f, 69); expect_identical(names(f), BDR_nn_feature_names()); expect_true(all(is.finite(f)))
    # rescaling all branch lengths and the age by the same factor changes nothing
    net2 <- net; net2$nodes$age <- net$nodes$age * 3.7; net2$edges$length <- net$edges$length * 3.7; net2$age <- net$age * 3.7
    expect_equal(BDR_nn_features(net2), f)
    expect_equal(unname(f["logS"]), log(sum(net$nodes$type == "tip")))
    expect_equal(unname(f["n_h"]), log1p(sum(net$nodes$type == "hybridization")))
    expect_equal(unname(f["has_h"]), as.numeric(any(net$nodes$type == "hybridization")))
    expect_true(f["hchild_sum"] <= 1 && all(f[c("hchild_mean", "hchild_max")] <= 1))
    expect_true(all(f[paste0("ltt", 1:20)] >= 0))
  }
  # no reticulations: the numbers of reticulations are 0, no missing values
  net <- make_net(21, "species", c(10, 30, 1, 3, 0, 0, 40)); f <- BDR_nn_features(net)
  expect_true(all(f[c("n_h", "n_i", "frac_h", "has_h", "hyb_age_mean", "hchild_max")] == 0)); expect_true(all(is.finite(f)))
})

test_that("the transformation of the parameters is exact and handles K just below the number of tips", {
  th <- rbind(c(1, 10, 0.5, 2, 0.1, 0.01, 50), c(50, 900, 5, 50, 5, 5, 999), c(0.2, 1.5, 0.02, 0.05, 0.002, 0.002, 13.5))
  S <- c(30, 120, 14)
  z <- BDR_nn_to_z(th, S); back <- do.call(rbind, lapply(1:3, function(i) BDR_nn_from_z(z[i, , drop = FALSE], S[i])))
  expect_equal(unname(back), unname(th), tolerance = 1e-5)
  # K may be below S by less than 1 (S is an integer): the edge is max(10, S - 1)
  z2 <- BDR_nn_to_z(matrix(c(1, 10, 0.5, 2, 0.1, 0.01, 99.6), 1), 100); expect_true(all(is.finite(z2)))
  e <- BDR_nn_edges(c(5, 10, 11, 100)); expect_equal(10^e$lo[7, ], c(10, 10, 10, 99))
})

test_that("the base-R forward pass gives the same log density as PyTorch", {
  for (k in 0:1) {
    d <- file.path(test_path("nn_toy"), paste0("member", k)); m <- BDR_nn_read_member(d)
    X <- as.matrix(utils::read.table(file.path(d, "test_x.txt"))); Z <- as.matrix(utils::read.table(file.path(d, "test_z.txt")))
    lt <- scan(file.path(d, "test_logp_torch.txt"), quiet = TRUE)
    expect_lt(max(abs(BDR_nn_logp(m, X, Z) - lt)), 1e-4)
  }
})

test_that("the sampler follows the mixture: draws have the right mean and covariance", {
  d <- file.path(test_path("nn_toy"), "member0"); m <- BDR_nn_read_member(d); X <- as.matrix(utils::read.table(file.path(d, "test_x.txt")))[1:2, ]
  fw <- list(BDR_nn_forward(m, X)); set.seed(3)
  Zs <- BDR_nn_sample_i(fw, 2, 40000)
  # mixture mean and covariance from the parameters
  p <- fw[[1]]; w <- exp(p$lw[2, ]); tri <- BDR_nn_tri(7); mean_th <- as.numeric(w %*% p$mu[2, , ])
  cov_th <- matrix(0, 7, 7)
  for (c in seq_along(w)) { L <- diag(p$dg[2, c, ], 7); L[cbind(tri$i, tri$j)] <- p$off[2, c, ]; Sg <- solve(L %*% t(L)); cov_th <- cov_th + w[c] * (Sg + tcrossprod(p$mu[2, c, ] - mean_th)) }
  expect_lt(max(abs(colMeans(Zs) - mean_th) / sqrt(diag(cov_th))), 0.05)
  expect_lt(max(abs(stats::cov(Zs) - cov_th) / sqrt(outer(diag(cov_th), diag(cov_th)))), 0.06)
})

test_that("BDR_NN runs end to end with the toy model, for both dd_types, and returns what it promises", {
  ref <- t(vapply(1:40, function(i) BDR_nn_features(make_net(100 + i)), numeric(69)))
  mod <- BDR_nn_build_model(test_path("nn_toy"), "species", ref, info = list(note = "toy"))
  expect_s3_class(mod, "bdr_nn_model"); expect_length(mod$members, 2)
  net <- make_net(7); S <- sum(net$nodes$type == "tip")
  r <- BDR_NN(net, "species", crown_age = 2 * net$age, model = mod, n_draws = 500, seed = 1)
  expect_s3_class(r, "bdr_nn")
  expect_identical(colnames(r$draws)[1:7], c("lambda_0", "lambda_s", "mu", "mu_s", "eta_h", "eta_i", "K"))
  expect_equal(dim(r$draws), c(500, 9)); expect_true(all(is.finite(r$draws))); expect_true(all(r$draws[, "K"] >= max(10, S - 1) - 1e-9 & r$draws[, "K"] <= 1000 + 1e-9))
  expect_true(all(r$draws[, "lambda_0"] >= 0.1 - 1e-9 & r$draws[, "lambda_0"] <= 100 + 1e-9))
  expect_equal(r$draws[, "eta_h"], r$draws[, "eta_tilde_h"] / r$draws[, "K"])
  s <- r$summary; expect_equal(s$median_per_time[s$parameter == "mu"], s$median[s$parameter == "mu"] / (2 * net$age)); expect_equal(s$median_per_time[s$parameter == "K"], s$median[s$parameter == "K"])
  expect_true(all(s$lower <= s$median & s$median <= s$upper))
  r2 <- BDR_NN(net, "species", model = mod, n_draws = 500, seed = 1); expect_equal(r2$draws, r$draws)          # reproducible with the seed
  expect_output(print(r), "lambda_0"); expect_equal(summary(r), r$summary)
  # the toy model was trained for the species model: the population model is refused; the model of the package is not there
  expect_error(BDR_NN(net, "population", model = mod), "trained for")
  mod_p <- mod; mod_p$dd_type <- "population"
  expect_identical(colnames(BDR_NN(net, "population", model = mod_p, n_draws = 50)$draws)[1:2], c("lambda", "lambda_s0"))
  # newick input and a network that is too small
  txt <- BDR_net2newick(net); r3 <- BDR_NN(txt, "species", model = mod, n_draws = 50); expect_equal(r3$tips, S)
  small <- BDR_newick2net("((A:1,B:1):1,(C:1,D:1):1);")
  expect_error(BDR_NN(small, "species", model = mod), "trained for")
  # no model given: the message names the download function (the folder is empty here, so a model that you downloaded yourself does not matter)
  empty <- tempfile("bdr_empty_"); dir.create(empty); old_opt <- options(BDR.model_dir = empty)
  err <- tryCatch(BDR_NN(net, "species", model = NULL, n_draws = 10), error = function(e) conditionMessage(e), finally = options(old_opt))
  expect_match(err, "BDR_nn_download_model", fixed = TRUE)
})
