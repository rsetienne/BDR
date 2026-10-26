# The right-hand side of the ODE is written in the style of DDD::dd_loglik_rhs (shifted copies of a
# zero-padded state vector, no matrix).  It must be identical to the product with the generator matrix,
# and the two ways of propagating the state (ODE solver or matrix exponential) must give the same likelihood.

test_that("the shift-based right-hand side equals the generator matrix times the state", {
  set.seed(1)
  for (pars in list(c(0.5, 1, 0.2, 0.3, 0.4, 0.6, 20), c(0.3, 2, 0.5, 0.05, 1.5, 2, 8), c(0.8, 3, 0.6, 0.05, 2.5, 2.5, Inf))) {
    for (mp in list(c(0, 0), c(0, 3), c(2, 0), c(2, 2), c(3, 1))) {     # (tracked, pooled) lineages
      A <- bdr_generator(mp[1], mp[2], pars, 5)
      op <- bdr_rhs_setup(mp[1], mp[2], pars, 5)
      x <- runif(nrow(A))
      expect_equal(op$rhs(0, x, NULL)[[1]], as.numeric(A %*% x), tolerance = 1e-12)
    }
  }
})

test_that("the ODE solver and the matrix exponential give the same likelihood", {
  set.seed(3)
  ntested <- 0
  for (i in 1:40) {
    pars <- c(runif(1, 0.3, 0.8), 10^runif(1, -0.3, 0.4), runif(1, 0.05, 0.3), runif(1, 0.05, 0.4),
              runif(1, 0.1, 0.8), runif(1, 0.1, 0.8), 30)
    sim <- bdr_sim(pars, age = 4)
    if (sum(sim$tes$nodes$type == "tip") > 7 || nrow(sim$tes$reticulations) == 0) next
    l1 <- bdr_loglik(pars, bdr_test_pars2(6), sim$tes, methode = "lsoda")
    l2 <- bdr_loglik(pars, bdr_test_pars2(6), sim$tes, methode = "analytical")
    expect_equal(l1, l2, tolerance = 1e-8)
    ntested <- ntested + 1
    if (ntested == 6) break
  }
  expect_gte(ntested, 4)
})

test_that("the default method is the odeint stepper of DDD and agrees with lsoda", {
  net <- bdr_example_network_introgression()
  pars <- c(0.4, 0.3, 0.1, 0.1, 0.3, 0.3, 30)
  expect_equal(bdr_loglik(pars, bdr_test_pars2(6), net),
               bdr_loglik(pars, bdr_test_pars2(6), net, methode = "odeint::runge_kutta_fehlberg78"))
  expect_equal(bdr_loglik(pars, bdr_test_pars2(6), net), bdr_loglik(pars, bdr_test_pars2(6), net, methode = "lsoda"),
               tolerance = 1e-8)
})

test_that("an unknown method is rejected and the solver tolerances can be set", {
  net <- bdr_example_network_fig1_left(); pars <- c(0.4, 0.3, 0.1, 0.1, 0.3, 0.3, 30)
  expect_error(bdr_loglik(pars, bdr_test_pars2(6), net, methode = "foo"))
  exact <- bdr_loglik(pars, bdr_test_pars2(6), net, methode = "analytical")
  loose <- bdr_loglik(pars, c(nmax = 6, cond = 0, verbose = 0, abstolint = 1e-8, reltolint = 1e-6), net)
  expect_equal(loose, exact, tolerance = 1e-5)
})
