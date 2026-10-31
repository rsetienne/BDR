# The direct right-hand side (rhs = "direct", new in 1.0.2): the same equation as the tables version, evaluated without
# storing the index and the coefficient of every term.

test_that("the direct right-hand side is the right-hand side of the tables, for both types of diversity dependence", {
  set.seed(1)
  pars_list <- list(c(1.2, 1.5, 0.3, 0.4, 0.3, 0.4, 8),
                    c(1.2, 1.5, 0.3, 0.4, 0.15, 0.25, 8, 0.5, 0.7, 0.6, 0.2),
                    c(0.7, 2, 0.1, 0.2, 0.4, 0.3, Inf, 0.2, 0.1, 0.05, 0.6))
  # no tracked entity; one single lineage; pairs (pending or not); mixtures; pooled lineages 0 to 4; unobserved species 0 to 4
  cases <- list(integer(0), 2L, c(2L, 2L), 5L, c(5L, 2L), c(2L, 5L, 5L), c(2L, 2L, 2L, 5L))
  worst <- 0
  for (dd in c("population", "species")) for (pars in pars_list) for (rad in cases) for (L in c(0, 1, 3)) for (nmax in c(0, 3)) {
    a <- bdr_rhs_setup(rad, L, pars, nmax, cpp = TRUE, dd_type = dd)
    b <- bdr_rhs_setup_direct(rad, L, pars, nmax, dd_type = dd)
    expect_equal(a$d, b$d)
    x <- runif(a$d); x[sample.int(a$d, max(1, a$d %/% 3))] <- 0
    ya <- bdr_rhs_eval(a$ptr, x); yb <- bdr_rhs_eval(b$ptr, x)
    worst <- max(worst, max(abs(ya - yb) / pmax(1, abs(ya))))
  }
  expect_lt(worst, 1e-12)
})

test_that("rhs = 'direct' gives the same log-likelihood as rhs = 'tables'", {
  pars <- c(1.2, 1.5, 0.3, 0.4, 0.15, 0.25, 8, 0.5, 0.7, 0.6, 0.2)
  nets <- list(rand_tree_net(c(3, 2.2, 1.4), seed = 3), hyb3_net(1.5, 1.0, 0.6), intro_net(1.5, 0.7), sister_net(1.5, 1.0, 0.6))
  for (net in nets) for (dd in c("population", "species")) for (cond in 0:1) {
    p2 <- bdr_test_pars2(8, cond)
    a <- suppressWarnings(bdr_loglik(pars, p2, net, dd_type = dd, rhs = "tables"))
    b <- suppressWarnings(bdr_loglik(pars, p2, net, dd_type = dd, rhs = "direct"))
    expect_equal(a, b, tolerance = 1e-7)                 # the two differ by the tolerance of the ODE solver
  }
})

test_that("rhs = 'direct' works with the other odeint steppers, and refuses the other methods", {
  pars <- c(1.2, 1.5, 0.3, 0.4, 0.15, 0.25, 8)
  net <- hyb3_net(1.5, 1.0, 0.6); p2 <- bdr_test_pars2(8)
  ref <- bdr_loglik(pars, p2, net)
  for (m in c("odeint::runge_kutta_cash_karp54", "odeint::runge_kutta_dopri5", "odeint::bulirsch_stoer")) {
    expect_equal(bdr_loglik(pars, p2, net, methode = m, rhs = "direct"), ref, tolerance = 1e-6)
  }
  expect_error(bdr_loglik(pars, p2, net, methode = "lsoda", rhs = "direct"), "odeint")
  expect_error(bdr_loglik(pars, p2, net, rhs = "x"))
})

test_that("bdr_ML(rhs = 'direct') gives the same maximum as the tables", {
  skip_on_cran()
  net <- hyb3_net(1.5, 1.0, 0.6)
  fixed <- c(1.5, 0.3, 0.4, 0.15, 0.25, 8)
  res <- lapply(c("tables", "direct"), function(r) {
    utils::capture.output(x <- bdr_ML(net, initparsopt = 0.8, idparsopt = 1, parsfix = fixed, nmax = 6, dd_type = "species", rhs = r,
                                      tol = c(1e-2, 1e-2, 1e-3), maxiter = 60))
    x
  })
  expect_equal(res[[1]]$loglik, res[[2]]$loglik, tolerance = 1e-6)
  expect_equal(res[[1]]$lambda, res[[2]]$lambda, tolerance = 1e-3)
})

test_that("the node step with the expansion in C++ is the node step of R, for every node of the test networks", {
  set.seed(5)
  pars_list <- list(c(1.2, 1.5, 0.3, 0.4, 0.15, 0.25, 8),
                    c(1.2, 1.5, 0.3, 0.4, 0.15, 0.25, 6, 0.5, 0.7, 0.6, 0.2),
                    c(0.7, 2, 0.1, 0.2, 0.4, 0.3, Inf, 0.2, 0.1, 0.05, 0.6))
  nets <- list(rand_tree_net(c(3, 2.2, 1.4), seed = 3), rand_tree_net(c(3, 2.2, 1.4, 0.9), seed = 8), hyb3_net(1.5, 1.0, 0.6),
               intro_net(1.5, 0.7), sister_net(1.5, 1.0, 0.6))
  nmax <- 4L
  worst <- 0; nev <- 0; types <- character(0)
  for (net in nets) {
    prep <- bdr_net_prepare(net)
    for (dd in c("population", "species")) for (pars in pars_list) {
      ents <- bdr_init_ents(prep); L <- prep$kinit - length(ents)
      tb <- bdr_state_table(vapply(ents, function(e) if (length(e) == 1) 2L else 5L, 1L), L, nmax)
      Q <- runif(tb$d); Q[sample.int(tb$d, tb$d %/% 3)] <- 0
      for (ev in prep$events) {
        a <- bdr_event(ev, Q, ents, L, pars, nmax, prep$ebound, dd)
        b <- bdr_event_direct(ev, Q, ents, L, pars, nmax, prep$ebound, dd)
        expect_equal(a$ents, b$ents); expect_equal(a$L, b$L); expect_equal(a$rad, b$rad); expect_equal(length(a$Q), length(b$Q))
        worst <- max(worst, max(abs(a$Q - b$Q) / pmax(1, abs(a$Q))))
        nev <- nev + 1; types <- c(types, ev$type)
        Q <- a$Q + 1e-3 * runif(length(a$Q)) * (a$Q > 0)          # continue from a state with a mixture of zero and nonzero entries
        ents <- a$ents; L <- a$L
      }
    }
  }
  expect_true(all(c("D", "H", "I") %in% types))
  expect_gt(nev, 50)
  expect_lt(worst, 1e-13)
})
