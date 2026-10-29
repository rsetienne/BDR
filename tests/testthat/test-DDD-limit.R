# When a 1-species completes its speciation at once (lambda very large), loses no subpopulation (mu_s = 0) and
# nothing hybridizes, the model is the diversity-dependent birth-death model of DDD with speciation rate
# lambda_s0 max(0, 1 - N/K) and extinction mu.  The difference is of order 1/lambda, so the likelihood is
# extrapolated to lambda = Inf from two large values of lambda.

test_that("the likelihood tends to the DDD likelihood when lambda goes to infinity", {
  skip_on_cran()
  brts <- c(3, 2.2, 1.4)
  net <- rand_tree_net(brts, seed = 1)
  for (K in c(10, 1e6)) {
    ref <- ref_dd_loglik(0.9, 0.2, K, brts, nmax = 25)
    ll <- vapply(c(50, 500), function(lam)
      bdr_loglik_net(c(lam, 0.9, 0.2, 0, 0, 0, K), bdr_test_pars2(8), net), 1)
    lim <- (500 * ll[2] - 50 * ll[1]) / 450                    # ll(lambda) = ll(Inf) + c / lambda
    expect_equal(lim, ref, tolerance = 1e-4)
    expect_gt(abs(ll[1] - ref), abs(ll[2] - ref))                  # and it approaches the limit
  }
})

test_that("DDD itself agrees with the reference of the test", {
  skip_on_cran()
  skip_if_not_installed("DDD")
  skip_if(!exists("dd_loglik", asNamespace("DDD")), "DDD has no dd_loglik")
  brts <- c(3, 2.2, 1.4)
  ref <- ref_dd_loglik(0.9, 0.2, 10, brts, nmax = 25)
  d <- tryCatch(DDD::dd_loglik(pars1 = c(0.9, 0.2, 10), pars2 = c(25, 1.3, 0, 1, 0, 2), brts = brts, missnumspec = 0), error = function(e) NA)
  skip_if(is.na(d), "dd_loglik could not be evaluated")
  expect_equal(ref, d, tolerance = 1e-6)
})
