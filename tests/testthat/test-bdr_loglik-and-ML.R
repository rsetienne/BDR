# Interface of bdr_loglik() and bdr_ML().

test_that("bdr_loglik returns -Inf for invalid parameters", {
  net <- star_net(3)
  expect_equal(bdr_loglik(c(-0.3, 0.1, 0.05, 0.05, 0.02, 0.01, 20), bdr_test_pars2(4), net), -Inf)
  expect_equal(bdr_loglik(c(0.3, 0.1, 0.05, 0.05, 0.02, NA, 20), bdr_test_pars2(4), net), -Inf)
  expect_equal(bdr_loglik(c(0.3, 0.1, 0.05), bdr_test_pars2(4), net), -Inf)
})

test_that("bdr_loglik requires a network of class bdrnet", {
  expect_error(bdr_loglik(c(0.3, 0.1, 0.05, 0.05, 0.02, 0.01, 20), bdr_test_pars2(4), list(events = 1)), "bdrnet")
  expect_error(bdr_network_check(1), "bdrnet")
})

test_that("bdr_loglik refuses networks that contain extinct species", {
  net <- make_test_net(c(3, 0, 0.5), c("root", "tip", "extinct"), rbind(c(1, 2), c(1, 3)), 3)
  expect_error(bdr_loglik(c(0.3, 0.1, 0.05, 0.05, 0.02, 0.01, 20), bdr_test_pars2(4), net), "extant")
})

test_that("the likelihood does not depend on the truncation nmax once it is large enough", {
  set.seed(2)
  pars <- c(0.5, 1, 0.2, 0.2, 0.3, 0.1, 20)
  for (i in 1:100) {                                   # draw a network that is small enough to be fast
    sim <- bdr_sim(pars, age = 3)
    if (sum(sim$tes$nodes$type == "tip") <= 6) break
  }
  expect_lte(sum(sim$tes$nodes$type == "tip"), 6)
  expect_equal(bdr_loglik(pars, bdr_test_pars2(8), sim$tes),
               bdr_loglik(pars, bdr_test_pars2(10), sim$tes), tolerance = 1e-6)
})

test_that("the example networks have finite likelihoods and are valid", {
  pars <- c(0.4, 0.3, 0.1, 0.1, 0.3, 0.3, 30)
  for (net in list(bdr_example_network_fig1_left(), bdr_example_network_introgression())) {
    expect_true(bdr_network_check(net))
    expect_true(is.finite(bdr_loglik(pars, bdr_test_pars2(6), net)))
  }
  expect_equal(bdr_example_network_fig1_left()$reticulations$type, "hybridization")
  expect_equal(bdr_example_network_introgression()$reticulations$type, "introgression")
})

test_that("hybridization and introgression are different events", {
  # the same two subdivisions followed by a hybridization (a species is created) or an introgression (not):
  # with eta_h = 0 only the introgression network has positive likelihood, and vice versa
  pars_i <- c(0.2, 1, 0.1, 0.1, 0, 0.5, 30); pars_h <- c(0.2, 1, 0.1, 0.1, 0.5, 0, 30)
  hyb <- bdr_example_network_fig1_left(); intro <- bdr_example_network_introgression()
  expect_true(is.finite(bdr_loglik(pars_i, bdr_test_pars2(6), intro)))
  expect_equal(bdr_loglik(pars_h, bdr_test_pars2(6), intro), -Inf)
  expect_true(is.finite(bdr_loglik(pars_h, bdr_test_pars2(6), hyb)))
  expect_equal(bdr_loglik(pars_i, bdr_test_pars2(6), hyb), -Inf)
})

test_that("the package self-test passes", {
  res <- NULL
  utils::capture.output(res <- bdr_selftest())
  expect_true(res)
})

test_that("bdr_ML finds a maximum at least as high as the starting value", {
  skip_on_cran()
  set.seed(7)
  for (i in 1:50) {
    sim <- bdr_sim(c(0.5, 1, 0.2, 0.2, 0, 0, 20), age = 4)
    nt <- sum(sim$tes$nodes$type == "tip")
    if (nt >= 4 && nt <= 6) break
  }
  net <- sim$tes
  fixed <- c(1, 0.2, 0.2, 0, 0, 20)            # lambda_s0, mu0, mu_s0, eta_h0, eta_i0, K
  ll0 <- bdr_loglik(c(0.3, fixed), bdr_test_pars2(6), net)
  utils::capture.output(res <- bdr_ML(net, initparsopt = 0.3, idparsopt = 1, parsfix = fixed, nmax = 6,
                                      tol = c(1e-2, 1e-2, 1e-3), maxiter = 60))
  expect_s3_class(res, "data.frame")
  expect_named(res, c("lambda0", "lambda_s0", "mu0", "mu_s0", "eta_h0", "eta_i0", "K", "loglik", "df", "conv"))
  expect_equal(res$conv, 0)
  expect_equal(res$df, 1)
  expect_gte(res$loglik, ll0 - 1e-8)
  expect_equal(res$loglik, bdr_loglik(c(res$lambda0, fixed), bdr_test_pars2(6), net), tolerance = 1e-6)
})

test_that("bdr_ML rejects incoherent parameter specifications", {
  net <- star_net(3)
  utils::capture.output(res <- bdr_ML(net, initparsopt = c(0.3, 0.1), idparsopt = c(1, 5), parsfix = c(1, 2), nmax = 4))
  expect_equal(res$loglik, -1)
})
