# The ODE system solved in C++ with the steppers of Boost.odeint (Rcpp), as in DDD.

odeint_steppers <- c("odeint::runge_kutta_fehlberg78", "odeint::runge_kutta_cash_karp54",
                     "odeint::runge_kutta_dopri5", "odeint::bulirsch_stoer")

test_that("the C++ right-hand side equals the right-hand side in R", {
  set.seed(1)
  for (pars in list(c(0.5, 1, 0.2, 0.3, 0.4, 0.6, 20), c(0.3, 2, 0.5, 0.05, 1.5, 2, 8), c(0.8, 3, 0.6, 0.05, 2.5, 2.5, Inf))) {
    for (mp in list(c(0, 0), c(0, 3), c(2, 0), c(2, 2), c(3, 1))) {     # (tracked, pooled) lineages
      op <- bdr_rhs_setup(mp[1], mp[2], pars, 6, cpp = TRUE)
      x <- runif(op$d)
      expect_equal(bdr_rhs_eval(op$ptr, x), op$rhs(0, x, NULL)[[1]], tolerance = 1e-12)
      # and the generator matrix
      expect_equal(bdr_rhs_eval(op$ptr, x), as.numeric(bdr_generator(mp[1], mp[2], pars, 6) %*% x), tolerance = 1e-12)
    }
  }
})

test_that("the integrator solves a linear system exactly (dx/dt = -(1:3) x)", {
  ptr <- bdr_rhs_create(-(1:3), integer(0), numeric(0))            # no gain terms, only the diagonal
  for (st in odeint_steppers) {
    y <- bdr_integrate_odeint(ptr, c(1, 2, 3), 0, 1.5, 1e-14, 1e-12, st)
    expect_equal(y, c(1, 2, 3) * exp(-(1:3) * 1.5), tolerance = 1e-9)
  }
  # a coupled system: dx1/dt = -x1, dx2/dt = x1 - 2 x2 (S, C as vectors of a d x nt matrix, 1-based sources)
  ptr2 <- bdr_rhs_create(c(-1, -2), c(3L, 1L), c(0, 1))             # term 1: state 2 receives from state 1
  y <- bdr_integrate_odeint(ptr2, c(1, 0), 0, 2, 1e-14, 1e-12, "odeint::runge_kutta_dopri5")
  expect_equal(y, c(exp(-2), exp(-2) - exp(-4)), tolerance = 1e-9)
})

test_that("no time passes: the state is returned unchanged", {
  ptr <- bdr_rhs_create(-(1:3), integer(0), numeric(0))
  expect_equal(bdr_integrate_odeint(ptr, c(1, 2, 3), 2, 2, 1e-10, 1e-8, "odeint::runge_kutta_dopri5"), c(1, 2, 3))
})

test_that("errors in the C++ code are reported to R", {
  ptr <- bdr_rhs_create(-(1:3), integer(0), numeric(0))
  expect_error(bdr_integrate_odeint(ptr, c(1, 2, 3), 0, 1, 1e-10, 1e-8, "odeint::foo"), "unknown stepper")
  expect_error(bdr_integrate_odeint(ptr, c(1, 2), 0, 1, 1e-10, 1e-8, "odeint::runge_kutta_dopri5"), "wrong length")
  expect_error(bdr_rhs_create(c(-1, -2), c(1L, 2L, 3L), c(1, 1, 1)), "inconsistent")
  expect_error(bdr_rhs_create(c(-1, -2), c(1L, 7L), c(1, 1)), "out of range")
  expect_error(bdr_loglik(c(0.4, 0.3, 0.1, 0.1, 0.3, 0.3, 30), bdr_test_pars2(6), bdr_example_network_fig1_left(),
                          methode = "odeint::foo"))
})

test_that("every odeint stepper gives the same likelihood as the matrix exponential", {
  set.seed(3)
  ntested <- 0
  for (i in 1:40) {
    pars <- c(runif(1, 0.3, 0.8), 10^runif(1, -0.3, 0.4), runif(1, 0.05, 0.3), runif(1, 0.05, 0.4),
              runif(1, 0.1, 0.8), runif(1, 0.1, 0.8), 30)
    sim <- bdr_sim(pars, age = 4)
    if (sum(sim$tes$nodes$type == "tip") > 7 || nrow(sim$tes$reticulations) == 0) next
    ref <- bdr_loglik(pars, bdr_test_pars2(6), sim$tes, methode = "analytical")
    for (st in odeint_steppers) {
      expect_equal(bdr_loglik(pars, bdr_test_pars2(6), sim$tes, methode = st), ref, tolerance = 1e-8)
    }
    ntested <- ntested + 1
    if (ntested == 4) break
  }
  expect_gte(ntested, 3)
})

test_that("the odeint steppers give the same probability of the conditioning event as lsoda", {
  pars <- c(0.5, 1, 0.4, 0.3, 0.6, 0.4, 10)
  for (soc in 1:2) for (cond in 1:2) {
    ref <- bdr_cond_logprob(pars, 3, soc, S = 3, missnumspec = 0, nmax = 8, cond = cond, methode = "lsoda",
                            atol = 1e-14, rtol = 1e-12)
    for (st in odeint_steppers) {
      expect_equal(bdr_cond_logprob(pars, 3, soc, S = 3, missnumspec = 0, nmax = 8, cond = cond, methode = st,
                                    atol = 1e-14, rtol = 1e-12), ref, tolerance = 1e-7)
    }
  }
})

test_that("the conditioned likelihood can be computed with the odeint steppers", {
  net <- bdr_example_network_fig1_left(); pars <- c(0.4, 0.3, 0.1, 0.1, 0.3, 0.3, 12)
  p2 <- c(nmax = 10, cond = 1, verbose = 0)
  expect_equal(bdr_loglik(pars, p2, net), bdr_loglik(pars, p2, net, methode = "lsoda"), tolerance = 1e-7)
})

test_that("bdr_ML works with an odeint stepper", {
  skip_on_cran()
  set.seed(7)
  for (i in 1:50) {
    sim <- bdr_sim(c(0.5, 1, 0.2, 0.2, 0, 0, 20), age = 4)
    nt <- sum(sim$tes$nodes$type == "tip")
    if (nt >= 4 && nt <= 6) break
  }
  fixed <- c(1, 0.2, 0.2, 0, 0, 20)
  utils::capture.output(res <- bdr_ML(sim$tes, initparsopt = 0.3, idparsopt = 1, parsfix = fixed, nmax = 6,
                                      tol = c(1e-2, 1e-2, 1e-3), maxiter = 60, methode = "odeint::runge_kutta_dopri5"))
  expect_equal(res$conv, 0)
  expect_equal(res$loglik, bdr_loglik(c(res$lambda0, fixed), bdr_test_pars2(6), sim$tes, methode = "lsoda"), tolerance = 1e-5)
})
