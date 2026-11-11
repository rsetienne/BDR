# The parameters and rates of version 1.0.0: 7 parameters (equal hybridization rates and equal introgression rates)
# or 11 parameters (rates that depend on the types of the two species).

test_that("a vector of 7 parameters is expanded to 11 with equal rates", {
  p <- c(0.5, 1, 0.1, 0.2, 0.3, 0.4, 20)
  expect_equal(BDR_pars11(p), c(p, 0.3, 0.3, 0.4, 0.4))
  expect_equal(BDR_pars11(c(p, 1, 2, 3, 4)), c(p, 1, 2, 3, 4))
  expect_length(BDR_par_names, 11)
})

test_that("only the subdivision rate depends on the number of subpopulations", {
  p <- c(0.5, 1.5, 0.1, 0.2, 0.3, 0.4, 20, 0.11, 0.12, 0.13, 0.14)
  r <- BDR_rates_vec(p, c(0, 10, 20, 30))
  expect_equal(r$ls, c(1.5, 0.75, 0, 0))                      # lambda_s0 max(0, 1 - N / K)
  expect_equal(c(r$lam, r$mu, r$mus), c(0.5, 0.1, 0.2))
  expect_equal(c(r$eh11, r$eh01, r$eh00), c(0.3, 0.11, 0.12))
  expect_equal(c(r$ei11, r$ei01, r$ei00), c(0.4, 0.13, 0.14))
})

test_that("invalid parameters are recognized", {
  ok <- c(0.5, 1, 0.1, 0.2, 0.3, 0.4, 20)
  expect_true(BDR_pars_ok(ok)); expect_true(BDR_pars_ok(c(ok, 0.1, 0.1, 0.1, 0.1)))
  expect_false(BDR_pars_ok(ok[1:6])); expect_false(BDR_pars_ok(c(ok, 1)))
  expect_false(BDR_pars_ok(replace(ok, 1, -0.1))); expect_false(BDR_pars_ok(replace(ok, 5, NA)))
  expect_false(BDR_pars_ok(replace(ok, 7, 0)))
})

test_that("BDR_loglik returns -Inf for invalid parameters", {
  net <- crown_net(3)
  expect_equal(BDR_loglik(c(-0.3, 0.1, 0.05, 0.05, 0.02, 0.01, 20), BDR_test_pars2(4), net), -Inf)
  expect_equal(BDR_loglik(c(0.3, 0.1, 0.05, 0.05, 0.02, NA, 20), BDR_test_pars2(4), net), -Inf)
  expect_equal(BDR_loglik(c(0.3, 0.1, 0.05), BDR_test_pars2(4), net), -Inf)
})

test_that("7 parameters and the same rates written as 11 parameters give the same likelihood", {
  net <- hyb3_net(1.5, 1.0, 0.6)
  p7 <- c(1.2, 1.5, 0.3, 0.4, 0.3, 0.4, 8)
  expect_equal(BDR_loglik(p7, BDR_test_pars2(8), net), BDR_loglik(c(p7, 0.3, 0.3, 0.4, 0.4), BDR_test_pars2(8), net), tolerance = 1e-12)
  net2 <- intro_net(1.5, 0.7)
  expect_equal(BDR_loglik(p7, BDR_test_pars2(8), net2), BDR_loglik(c(p7, 0.3, 0.3, 0.4, 0.4), BDR_test_pars2(8), net2), tolerance = 1e-12)
})

test_that("named parameter vectors give the same results as unnamed ones (likelihood and simulation)", {
  pn <- c(lambda = 1.2, lambda_s0 = 1.5, mu = 0.3, mu_s = 0.4, eta_h = 0.3, eta_i = 0.4, K = 8)
  expect_null(names(BDR_pars11(pn)))
  expect_null(names(BDR_rates_vec(pn, 3)$ls))
  net <- hyb3_net(1.5, 1.0, 0.6)
  expect_equal(BDR_loglik(pn, BDR_test_pars2(8), net), BDR_loglik(unname(pn), BDR_test_pars2(8), net), tolerance = 1e-14)
  pn <- c(lambda = 1.5, lambda_s0 = 2.5, mu = 0.2, mu_s = 0.4, eta_h = 0.03, eta_i = 0, K = 12)
  set.seed(11); a <- BDR_sim(pn, age = 5)
  set.seed(11); b <- BDR_sim(unname(pn), age = 5)
  expect_identical(a$newick_tes, b$newick_tes)
  expect_gt(sum(a$tes$nodes$type == "tip"), 2)             # before 1.0.1 a named vector gave one or two tips
})
