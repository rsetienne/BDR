# Uniformization (methode = "uniformization", the default since version 1.0.16) and the rewritten direct right-hand side
# (rhs = "direct"; "auto" chooses it for the methods in C++).
#
# The equation between two nodes is dx/dt = A x.  Uniformization writes exp(A t) x as a sum of the vectors P^k x, P = I + A / Lambda,
# with Poisson weights (see BDR_integrate_unif in src/bdr_odeint.cpp).  The tests compare it with the matrix exponential of the
# generator matrix that R builds, and with the other methods.

unif_pars <- list(c(1.2, 1.5, 0.3, 0.4, 0.3, 0.4, 8),
                  c(1.2, 1.5, 0.3, 0.4, 0.15, 0.25, 8, 0.5, 0.7, 0.6, 0.2),
                  c(0.7, 2, 0.1, 0.2, 0.4, 0.3, Inf, 0.2, 0.1, 0.05, 0.6),
                  c(1, 5, 0.3, 0.5, 0.05, 0.05, 30))
unif_cases <- list(list(rad = integer(0), L = 2L, nmax = 5L), list(rad = 2L, L = 1L, nmax = 4L), list(rad = c(2L, 5L), L = 0L, nmax = 3L),
                   list(rad = c(5L, 2L), L = 2L, nmax = 2L))

test_that("uniformization is the default method, and the right-hand side is chosen with it", {
  expect_equal(BDR_methods[1], "uniformization")
  expect_equal(formals(BDR_loglik)$methode, quote(BDR_methods))
  expect_equal(eval(formals(BDR_loglik)$rhs)[1], "auto")
  expect_equal(eval(formals(BDR_ML)$rhs)[1], "auto")
  expect_true(BDR_cpp_method("uniformization")); expect_true(BDR_cpp_method("odeint::runge_kutta_dopri5"))
  expect_false(BDR_cpp_method("lsoda")); expect_false(BDR_cpp_method("scipy::dop853"))
  # "auto" is "direct" for the methods in C++ and "tables" for the others: the number of evaluations of the direct right-hand
  # side tells which one was used (the tables in C++ are counted too, so compare the likelihood and look at the arrays instead)
  net <- hyb3_net(1.5, 1.0, 0.6); p2 <- BDR_test_pars2(6)
  a <- BDR_loglik(pars_eq, p2, net); b <- BDR_loglik(pars_eq, p2, net, rhs = "direct"); cc <- BDR_loglik(pars_eq, p2, net, rhs = "tables")
  expect_identical(a, b)
  expect_lt(abs(a - cc), 1e-9)
  expect_true(is.finite(BDR_loglik(pars_eq, p2, net, methode = "lsoda")))                 # "auto" gives the tables that lsoda needs
  expect_error(BDR_loglik(pars_eq, p2, net, methode = "lsoda", rhs = "direct"), "uniformization")
  expect_error(BDR_loglik(pars_eq, p2, net, methode = "analytical", rhs = "direct"), "odeint")
})

test_that("the numbers that the uniformization needs are right: the largest rate, and a bound of the column sums", {
  for (dd in c("population", "species")) for (pars in unif_pars) for (cs in unif_cases) {
    A <- BDR_generator(cs$rad, cs$L, pars, cs$nmax, dd)
    a <- BDR_rhs_info(BDR_rhs_setup(cs$rad, cs$L, pars, cs$nmax, cpp = TRUE, dd_type = dd)$ptr)
    b <- BDR_rhs_info(BDR_rhs_setup_direct(cs$rad, cs$L, pars, cs$nmax, dd_type = dd)$ptr)
    expect_equal(a[["d"]], nrow(A)); expect_equal(b[["d"]], nrow(A))
    expect_equal(a[["max_rate"]], max(-diag(A)), tolerance = 1e-13)
    expect_equal(b[["max_rate"]], max(-diag(A)), tolerance = 1e-13)
    expect_equal(a[["max_colsum"]], max(colSums(A)), tolerance = 1e-10)               # the tables: the exact value
    exact <- max(0, max(colSums(A)))
    expect_gte(b[["max_colsum"]], exact - 1e-10 * max(1, exact))                       # the direct code: an upper bound ...
    expect_lte(b[["max_colsum"]], exact + 0.05 * max(-diag(A)))                        # ... that is close
  }
})

test_that("uniformization gives the matrix exponential, with both right-hand sides", {
  set.seed(11)
  worst <- 0
  for (dd in c("population", "species")) for (pars in unif_pars) for (cs in unif_cases) {
    A <- BDR_generator(cs$rad, cs$L, pars, cs$nmax, dd); d <- nrow(A)
    opt <- BDR_rhs_setup(cs$rad, cs$L, pars, cs$nmax, cpp = TRUE, dd_type = dd)
    opd <- BDR_rhs_setup_direct(cs$rad, cs$L, pars, cs$nmax, dd_type = dd)
    x <- runif(d); x[sample.int(d, d %/% 2)] <- 0; x <- x / sum(x)
    for (dt in c(0.03, 0.7)) {
      ref <- as.numeric(Matrix::expm(Matrix::Matrix(A * dt)) %*% x)
      for (op in list(opt, opd)) {
        y <- BDR_integrate_unif(op$ptr, x, dt, 1e-16)
        expect_length(y, d)
        expect_true(all(y >= -1e-18))
        worst <- max(worst, max(abs(y - ref)) / max(ref))
      }
    }
  }
  expect_lt(worst, 1e-11)
})

test_that("uniformization handles the special cases", {
  cs <- unif_cases[[2]]; pars <- unif_pars[[1]]
  op <- BDR_rhs_setup_direct(cs$rad, cs$L, pars, cs$nmax)
  d <- op$d; x <- rep(1 / d, d)
  expect_equal(BDR_integrate_unif(op$ptr, x, 0), x)                                    # no time passes
  expect_equal(BDR_integrate_unif(op$ptr, numeric(d), 0.5), numeric(d))                # the zero vector stays zero
  expect_error(BDR_integrate_unif(op$ptr, x[-1], 0.5), "wrong length")
  # all rates zero: nothing happens
  op0 <- BDR_rhs_setup_direct(cs$rad, cs$L, c(0, 0, 0, 0, 0, 0, 5), cs$nmax)
  expect_equal(BDR_rhs_info(op0$ptr)[["max_rate"]], 0)
  expect_equal(BDR_integrate_unif(op0$ptr, x, 2), x)
  # a long interval (many terms; the weights are computed without exp(-Lambda t)): against the matrix exponential
  A <- BDR_generator(cs$rad, cs$L, pars, cs$nmax)
  Lam <- BDR_rhs_info(op$ptr)[["max_rate"]]; dt <- 900 / Lam
  ref <- as.numeric(Matrix::expm(Matrix::Matrix(A * dt)) %*% x)
  y <- BDR_integrate_unif(op$ptr, x, dt, 1e-16)
  expect_lt(max(abs(y - ref)) / max(ref), 1e-9)
  # a very large vector: the vectors are scaled down inside, and the result is the large multiple of the usual result
  y1 <- BDR_integrate_unif(op$ptr, x, 0.4, 1e-16); y2 <- BDR_integrate_unif(op$ptr, x * 1e200, 0.4, 1e-16)
  expect_lt(max(abs(y2 / 1e200 - y1)) / max(y1), 1e-13)
  # a proper Markov chain (the equations of the conditioning): probability is conserved up to the truncation
  opc <- BDR_cond_rhs_setup(6, BDR_pars11(pars), 1:4)
  ptr <- BDR_rhs_create(opc$dg, opc$S, opc$C)
  expect_lte(BDR_rhs_info(ptr)[["max_colsum"]], 1e-12)
  y0 <- numeric(opc$d); y0[2] <- 1
  p <- BDR_integrate_unif(ptr, y0, 1.0, 1e-16)
  expect_true(all(p >= 0)); expect_lte(sum(p), 1 + 1e-12); expect_gt(sum(p), 0.5)
})

test_that("the relative tolerance sets where the sum stops: a larger tolerance needs fewer terms and is less accurate", {
  cs <- unif_cases[[4]]; pars <- unif_pars[[4]]
  op <- BDR_rhs_setup_direct(cs$rad, cs$L, pars, cs$nmax); d <- op$d
  A <- BDR_generator(cs$rad, cs$L, pars, cs$nmax)
  set.seed(3); x <- runif(d); x <- x / sum(x)
  ref <- as.numeric(Matrix::expm(Matrix::Matrix(A * 0.5)) %*% x)
  n <- numeric(0); err <- numeric(0)
  for (eps in c(1e-16, 1e-10, 1e-5)) {
    BDR_rhs_counter(TRUE)
    y <- BDR_integrate_unif(op$ptr, x, 0.5, eps)
    n <- c(n, BDR_rhs_counter(TRUE)); err <- c(err, abs(sum(y) - sum(ref)) / sum(ref))
  }
  expect_true(n[1] > n[2] && n[2] > n[3])
  expect_lt(err[1], 1e-12); expect_lt(err[2], 1e-10); expect_lt(err[3], 1e-5)       # the error is below the tolerance
  expect_gt(err[3], err[1])
  # values outside 1e-16 .. 1e-3 are set to the nearest limit
  BDR_rhs_counter(TRUE); invisible(BDR_integrate_unif(op$ptr, x, 0.5, 0)); n0 <- BDR_rhs_counter(TRUE)
  expect_equal(n0, n[1])
  BDR_rhs_counter(TRUE); invisible(BDR_integrate_unif(op$ptr, x, 0.5, 1)); n1 <- BDR_rhs_counter(TRUE)
  BDR_rhs_counter(TRUE); invisible(BDR_integrate_unif(op$ptr, x, 0.5, 1e-3)); n2 <- BDR_rhs_counter(TRUE)
  expect_equal(n1, n2)
})

test_that("uniformization gives the likelihood of the other methods: networks, both models, conditioning, missing species", {
  T <- 1.5
  nets <- list(hyb3 = hyb3_net(T, 1.0, 0.6), intro = intro_net(T, 0.7), sister = sister_net(T, 1.0, 0.6),
               hyb_sub = make_test_net(c(T, 1.1, 0.5, 0, 0), c("root", "hybridization", "subdivision", "tip", "tip"), c(1, 1, 2, 3, 3), c(2, 2, 3, 4, 5), T),
               tree = rand_tree_net(c(2, 1.6, 1.1, 0.7, 0.3), seed = 3))
  # the matrix exponential (small networks and a small nmax, because it works with full matrices)
  for (dd in c("population", "species")) for (net in nets[c("hyb3", "intro", "sister")]) {
    p2 <- BDR_test_pars2(4)
    ref <- BDR_loglik_net(pars_neq, p2, net, methode = "analytical", dd_type = dd)
    expect_true(is.finite(ref))
    for (r in c("direct", "tables")) expect_lt(abs(BDR_loglik_net(pars_neq, p2, net, dd_type = dd, rhs = r) - ref), 2e-9)
  }
  # the stepper of versions up to 1.0.15 with strict tolerances, for all networks
  for (dd in c("population", "species")) for (pars in list(pars_eq, pars_neq)) for (net in nets) {
    p2 <- BDR_test_pars2(8); strict <- p2; strict[4:5] <- c(1e-15, 1e-12)
    ref <- BDR_loglik_net(pars, strict, net, methode = "odeint::runge_kutta_fehlberg78", dd_type = dd, rhs = "tables")
    expect_true(is.finite(ref))
    for (r in c("direct", "tables")) expect_lt(abs(BDR_loglik_net(pars, p2, net, dd_type = dd, rhs = r) - ref), 2e-9)
  }
  # conditioning, a missing species, the uniform root state: against the default of version 1.0.15
  for (cond in 1:2) for (net in list(stem_net(1.5), crown_net(1.5), nets$hyb3)) for (rs in c("all0", "uniform")) {
    p2 <- BDR_test_pars2(8, cond = cond)
    old <- BDR_loglik_net(pars_eq, p2, net, missnumspec = 1L, root_state = rs, methode = "odeint::runge_kutta_fehlberg78", rhs = "tables")
    new <- BDR_loglik_net(pars_eq, p2, net, missnumspec = 1L, root_state = rs)
    expect_lt(abs(new - old), 1e-7)
  }
})

test_that("uniformization needs fewer evaluations of the right-hand side than the stepper of versions up to 1.0.15", {
  net <- rand_tree_net(c(2, 1.6, 1.1, 0.7, 0.3), seed = 3); p2 <- BDR_test_pars2(8)
  BDR_rhs_counter(TRUE); a <- BDR_loglik(pars_eq, p2, net); n_unif <- BDR_rhs_counter(TRUE)
  b <- BDR_loglik(pars_eq, p2, net, methode = "odeint::runge_kutta_fehlberg78"); n_rk <- BDR_rhs_counter(TRUE)
  expect_lt(abs(a - b), 1e-7)
  expect_gt(n_unif, 0)
  expect_lt(n_unif, n_rk / 2)
})

test_that("BDR_ML works with the default method and gives the maximum of the method of version 1.0.15", {
  skip_on_cran()
  net <- hyb3_net(1.5, 1.0, 0.6)
  fixed <- c(1.5, 0.3, 0.4, 0.15, 0.25, 8)
  res <- lapply(list(list(m = "uniformization", r = "auto"), list(m = "odeint::runge_kutta_fehlberg78", r = "tables")), function(s) {
    utils::capture.output(x <- BDR_ML(net, initparsopt = 0.8, idparsopt = 1, parsfix = fixed, nmax = 6, methode = s$m, rhs = s$r,
                                      tol = c(1e-2, 1e-2, 1e-3), maxiter = 60))
    x
  })
  expect_equal(res[[1]]$loglik, res[[2]]$loglik, tolerance = 1e-6)
  expect_equal(res[[1]]$lambda, res[[2]]$lambda, tolerance = 1e-3)
})
