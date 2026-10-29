# Interface of bdr_ML() and the likelihood used by it.

test_that("bdr_ML finds a maximum at least as high as the starting value, with 7 parameters", {
  skip_on_cran()
  set.seed(7)
  for (i in 1:100) {
    sim <- bdr_sim(c(0.8, 1.5, 0.2, 0.2, 0, 0, 20), age = 2)
    nt <- sum(sim$tes$nodes$type == "tip")
    if (nt >= 4 && nt <= 6) break
  }
  net <- sim$tes
  fixed <- c(1.5, 0.2, 0.2, 0, 0, 20)            # lambda_s0, mu, mu_s, eta_h, eta_i, K
  ll0 <- bdr_loglik(c(0.3, fixed), bdr_test_pars2(6), net)
  utils::capture.output(res <- bdr_ML(net, initparsopt = 0.3, idparsopt = 1, parsfix = fixed, nmax = 6,
                                      tol = c(1e-2, 1e-2, 1e-3), maxiter = 60))
  expect_s3_class(res, "data.frame")
  expect_named(res, c("lambda", "lambda_s0", "mu", "mu_s", "eta_h", "eta_i", "K", "eta_h_01", "eta_h_00", "eta_i_01", "eta_i_00",
                      "loglik", "df", "conv"))
  expect_equal(res$conv, 0)
  expect_equal(res$df, 1)
  expect_equal(c(res$eta_h_01, res$eta_h_00, res$eta_i_01, res$eta_i_00), c(0, 0, 0, 0))     # equal rates with 7 parameters
  expect_gte(res$loglik, ll0 - 1e-8)
  expect_equal(res$loglik, bdr_loglik(c(res$lambda, fixed), bdr_test_pars2(6), net), tolerance = 1e-6)
})

test_that("bdr_ML works with 11 parameters, in which the rates depend on the types of the species", {
  skip_on_cran()
  net <- hyb3_net(1.5, 1.0, 0.6)
  fixed <- c(1.2, 1.5, 0.3, 0.4, 0.15, 0.25, 8, 0.7, 0.6, 0.2)       # ids 1:7 and 9:11 are fixed except id 8 ...
  idparsopt <- 8; idparsfix <- setdiff(1:11, idparsopt)
  parsfix <- c(1.2, 1.5, 0.3, 0.4, 0.15, 0.25, 8, 0.7, 0.6, 0.2)
  utils::capture.output(res <- bdr_ML(net, initparsopt = 0.3, idparsopt = idparsopt, idparsfix = idparsfix, parsfix = parsfix,
                                      nmax = 6, tol = c(1e-2, 1e-2, 1e-3), maxiter = 60))
  expect_equal(res$conv, 0)
  expect_equal(res$eta_h_00, 0.7); expect_equal(res$eta_i_00, 0.2)
  p <- c(1.2, 1.5, 0.3, 0.4, 0.15, 0.25, 8, res$eta_h_01, 0.7, 0.6, 0.2)
  expect_equal(res$loglik, bdr_loglik(p, bdr_test_pars2(6), net), tolerance = 1e-6)
})

test_that("bdr_ML rejects incoherent parameter specifications", {
  net <- crown_net(3)
  utils::capture.output(res <- bdr_ML(net, initparsopt = c(0.3, 0.1), idparsopt = c(1, 5), parsfix = c(1, 2), nmax = 4))
  expect_equal(res$loglik, -1)
})

test_that("a refused network gives an error, not a number", {
  expect_error(bdr_ML(bdr_newick2net("((A:2,(H:2)#H1:0):3,(B:2,#H1:0):3);"), initparsopt = 0.3, idparsopt = 1,
                      parsfix = c(1.5, 0.2, 0.2, 0, 0, 20), nmax = 4), "length zero")
})
