# BDR_NN with missing species (since 1.0.18): models with a 70th input, log((tips + missnumspec) / tips), and the argument missnumspec of BDR_NN.
# tests/testthat/nn_toy70: a tiny toy model with 70 inputs (2 members, 2 layers of 16 units, 3 components, trained for 3 passes on 300 networks with missing species
# by models/training/v4/train_mdn.py); it is useless as an estimator but exercises every step.  tests/testthat/nn_toy is the toy model with 69 inputs.

sim_net <- function(seed, f = 1, pars = c(10, 30, 1, 3, 0.05, 0.05, 40)) {
  set.seed(seed)
  for (i in 1:50) { s <- BDR_sim_tes(pars, age = 1.7, soc = 2, dd_type = "species", maxtries = 1000, sampling_fraction = f); if (s$status == "ok" && s$n_sampled >= 8) return(s) }
  stop("no network")
}
ref70 <- function() t(vapply(1:40, function(i) { s <- sim_net(200 + i, f = c(1, 0.8, 0.5, 0.3)[i %% 4 + 1]); c(BDR_nn_features(s$tes), log(s$n_extant / s$n_sampled)) }, numeric(70)))
toy70 <- function(ref = ref70()) BDR_nn_build_model(test_path("nn_toy70"), "species", ref, info = list(note = "toy with 70 inputs"), prior = BDR_nn_lognormal_prior())
toy69 <- function() BDR_nn_build_model(test_path("nn_toy"), "species", t(vapply(1:40, function(i) BDR_nn_features(sim_net(100 + i)$tes), numeric(69))),
                                       info = list(note = "toy"), prior = BDR_nn_lognormal_prior())

test_that("the base-R forward pass of a model with 70 inputs gives the same log density as PyTorch", {
  for (k in 0:1) {
    d <- file.path(test_path("nn_toy70"), paste0("member", k)); m <- BDR_nn_read_member(d)
    X <- as.matrix(utils::read.table(file.path(d, "test_x.txt"))); Z <- as.matrix(utils::read.table(file.path(d, "test_z.txt")))
    expect_identical(ncol(X), 70L); expect_identical(ncol(m$layers[[1]]$W), 70L)
    expect_lt(max(abs(BDR_nn_logp(m, X, Z) - scan(file.path(d, "test_logp_torch.txt"), quiet = TRUE))), 1e-4)
  }
})

test_that("a model with 70 inputs is built with the names of its inputs and the range of the sampling; a wrong reference matrix is refused", {
  ref <- ref70(); mod <- toy70(ref)
  expect_identical(BDR_nn_n_inputs(mod), 70L); expect_length(mod$feature_names, 70L); expect_identical(mod$feature_names[70], "log_missing_ratio")
  expect_identical(mod$feature_names[1:69], BDR_nn_feature_names())
  expect_equal(mod$sampling$min_fraction, min(exp(-ref[, 70]))); expect_true(mod$sampling$min_fraction < 1 && mod$sampling$min_fraction > 0)
  tot <- round(exp(ref[, match("logS", BDR_nn_feature_names())] + ref[, 70])); expect_equal(mod$sampling$max_species, max(tot))
  expect_equal(mod$sampling$share_complete, mean(ref[, 70] == 0))
  expect_length(mod$ref$min, 70L)
  expect_error(BDR_nn_build_model(test_path("nn_toy70"), "species", ref[, 1:69], prior = BDR_nn_lognormal_prior()), "inputs")      # 69 columns for a network with 70 inputs
  expect_error(BDR_nn_build_model(test_path("nn_toy"), "species", ref, prior = BDR_nn_lognormal_prior()), "inputs")                 # 70 columns for a network with 69 inputs
  expect_error(BDR_nn_build_model(test_path("nn_toy"), "species", ref[, 1:60]), "69 columns")
  m69 <- toy69(); expect_identical(BDR_nn_n_inputs(m69), 69L); expect_null(m69$sampling); expect_identical(m69$feature_names, BDR_nn_feature_names())
})

test_that("BDR_NN with missnumspec: the 70th input, the lower edge of K, the result and the printout", {
  mod <- toy70(); s <- sim_net(7, f = 0.6); net <- s$tes; S <- s$n_sampled; m <- s$n_extant - s$n_sampled; expect_gt(m, 0)
  r <- BDR_NN(net, "species", model = mod, n_draws = 400, seed = 1, check = FALSE, missnumspec = m)
  expect_s3_class(r, "bdr_nn"); expect_identical(r$tips, S); expect_identical(r$missnumspec, as.integer(m)); expect_identical(r$n_extant, as.integer(S + m)); expect_equal(r$sampling_fraction, S / (S + m))
  expect_equal(dim(r$draws), c(400, 9)); expect_true(all(is.finite(r$draws)))
  expect_true(all(r$draws[, "K"] >= S + m - 1 - 1e-9))                    # K cannot be below all extant species minus 1
  # the same draws as the internal posterior with the 70th input log((S + m) / S) and S + m species
  set.seed(1); th <- BDR_nn_posterior(mod, matrix(c(BDR_nn_features(net), log((S + m) / S)), 1), S + m, 400)[[1]]
  expect_equal(unname(r$draws[, "K"]), unname(th[, "K"])); expect_equal(unname(r$draws[, "mu"]), unname(th[, "mu"]))
  expect_output(print(r), paste0(m, " missing species")); expect_output(print(r), "sampling fraction")
  # complete network: the 70th input is 0
  r0 <- BDR_NN(net, "species", model = mod, n_draws = 400, seed = 1, check = FALSE)
  set.seed(1); th0 <- BDR_nn_posterior(mod, matrix(c(BDR_nn_features(net), 0), 1), S, 400)[[1]]
  expect_equal(unname(r0$draws[, "K"]), unname(th0[, "K"])); expect_identical(r0$missnumspec, 0L); expect_identical(r0$n_extant, as.integer(S)); expect_equal(r0$sampling_fraction, 1)
  expect_false(isTRUE(all.equal(r0$draws, r$draws)))                    # the number of missing species changes the posterior
  expect_false(any(grepl("missing species", capture.output(print(r0)))))
  # the posterior function takes 70 columns and refuses the wrong number
  expect_error(BDR_nn_posterior(mod, matrix(BDR_nn_features(net), 1), S, 10), "70 columns")
})

test_that("a model with 69 inputs (trained on complete networks) refuses missnumspec > 0 and is unchanged for missnumspec = 0", {
  mod <- toy69(); s <- sim_net(7, f = 0.6); net <- s$tes; S <- s$n_sampled
  expect_error(BDR_NN(net, "species", model = mod, n_draws = 50, missnumspec = 3), "trained on complete networks only")
  r <- BDR_NN(net, "species", model = mod, n_draws = 300, seed = 2, check = FALSE)
  r0 <- BDR_NN(net, "species", model = mod, n_draws = 300, seed = 2, check = FALSE, missnumspec = 0)
  expect_identical(r$draws, r0$draws)
  set.seed(2); th <- BDR_nn_posterior(mod, matrix(BDR_nn_features(net), 1), S, 300)[[1]]      # as before 1.0.18
  expect_equal(unname(r$draws[, "K"]), unname(th[, "K"]))
  expect_identical(r$missnumspec, 0L); expect_equal(r$sampling_fraction, 1)
})

test_that("missnumspec must be one whole number of 0 or more", {
  mod <- toy70(); net <- sim_net(7)$tes
  for (bad in list(-1, 1.5, NA, NA_real_, c(1, 2), "3", Inf, numeric(0)))
    expect_error(BDR_NN(net, "species", model = mod, n_draws = 10, missnumspec = bad), "missnumspec must be one whole number")
  expect_s3_class(BDR_NN(net, "species", model = mod, n_draws = 10, check = FALSE, missnumspec = 2L), "bdr_nn")
})

test_that("BDR_NN warns when the sampling fraction or the number of extant species is outside those of the training networks", {
  mod <- toy70(); s <- sim_net(7, f = 0.6); net <- s$tes; S <- s$n_sampled
  w_ok <- BDR_NN(net, "species", model = mod, n_draws = 50, seed = 1, missnumspec = 0)$warnings
  expect_false(any(grepl("sampling fraction of the network", w_ok))); expect_false(any(grepl("more than any training network", w_ok)))
  m_low <- ceiling(S / mod$sampling$min_fraction) - S + 5                 # fraction below the smallest one of the training networks
  w1 <- BDR_NN(net, "species", model = mod, n_draws = 50, seed = 1, missnumspec = m_low)$warnings
  expect_true(any(grepl("below the smallest sampling fraction of the training networks", w1)))
  expect_false(any(grepl("log_missing_ratio", w1)))                       # the 70th input is reported by the specific message, not in the list of summary numbers
  mod2 <- mod; mod2$sampling$max_species <- S + 1                         # a clade larger than any training network
  w2 <- BDR_NN(net, "species", model = mod2, n_draws = 50, seed = 1, missnumspec = 2)$warnings
  expect_true(any(grepl("more than any training network", w2)))
})

test_that("the range check works with 70 columns (the 70th as a real number)", {
  ref <- ref70(); mod <- toy70(ref); x <- ref[1, ]
  expect_identical(dim(BDR_nn_outside_range(x, mod$ref)), c(1L, 70L)); expect_false(any(BDR_nn_outside_range(ref, mod$ref)))
  x2 <- x; x2[70] <- max(ref[, 70]) + 0.01; o <- BDR_nn_outside_range(x2, mod$ref)[1, ]; expect_true(o[70]); expect_false(any(o[1:69]))
})
