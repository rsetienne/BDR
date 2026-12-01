# The Python (SciPy) solvers, methode = "scipy::dop853" and "scipy::expm_multiply" (new in version 1.0.15).
# They need the R package reticulate, Python, NumPy and SciPy.  Without them the tests that run the solvers are skipped;
# the tests of the messages run always.

skip_if_no_python <- function() {
  ok <- BDR_python_available()
  if (!isTRUE(ok)) skip(paste("the Python solvers are not available:", attr(ok, "message")))
}

py_methods <- c("scipy::dop853", "scipy::expm_multiply")

test_that("BDR_python_available() answers TRUE or FALSE and says why", {
  ok <- BDR_python_available()
  expect_type(ok, "logical")
  expect_length(ok, 1)
  expect_true(is.character(attr(ok, "message")) && length(attr(ok, "message")) == 1)
})

test_that("the SciPy methods are listed, and they are not the default method", {
  expect_true(all(py_methods %in% BDR_methods))
  expect_false(BDR_methods[1] %in% py_methods)            # (the default is "uniformization" since 1.0.16; see test-uniformization.R)
  expect_equal(formals(BDR_loglik)$methode, quote(BDR_methods))
})

test_that("a SciPy method stops with a clear message when Python cannot be used", {
  testthat::local_mocked_bindings(
    BDR_python_available = function(quiet = TRUE) structure(FALSE, message = "reason for the test"))
  old <- .bdr_py$mod
  .bdr_py$mod <- NULL
  on.exit(.bdr_py$mod <- old, add = TRUE)
  net <- hyb3_net(1.5, 1.0, 0.6)
  for (m in py_methods) {
    expect_error(BDR_loglik(pars_eq, BDR_test_pars2(6), net, methode = m), "needs Python.*reason for the test.*BDR_python_available")
  }
  # the other methods are not affected
  expect_true(is.finite(BDR_loglik(pars_eq, BDR_test_pars2(6), net, methode = "lsoda")))
})

test_that("a SciPy method cannot be combined with rhs = 'direct'", {
  skip_if_no_python()
  expect_error(BDR_loglik(pars_eq, BDR_test_pars2(6), hyb3_net(1.5, 1.0, 0.6), methode = "scipy::dop853", rhs = "direct"), "odeint")
})

test_that("the operator in Python is the generator matrix of R", {
  skip_if_no_python()
  pars <- pars_neq
  for (case in list(list(rad = integer(0), L = 2L, nmax = 6L), list(rad = 2L, L = 1L, nmax = 6L), list(rad = c(2L, 5L), L = 0L, nmax = 5L))) {
    op <- BDR_rhs_setup(case$rad, case$L, pars, case$nmax, py = TRUE)
    A <- BDR_generator(case$rad, case$L, pars, case$nmax)
    set.seed(1); Q <- runif(op$d); Q <- Q / sum(Q)
    ref <- as.numeric(Matrix::expm(Matrix::Matrix(A * 0.7)) %*% Q)
    for (m in py_methods) {
      y <- BDR_py_propagate(op$pyop, Q, 0.7, 1e-14, 1e-10, m)
      expect_length(y, op$d)
      expect_lt(max(abs(y - ref)) / max(abs(ref)), 1e-8)
    }
    # the Python matrix has the same entries as the matrix of R
    expect_lt(max(abs(as.matrix(op$pyop$A) - A)), 1e-12)
  }
})

test_that("an operator with one state works (scalars are passed from R to Python as scalars)", {
  skip_if_no_python()
  op <- BDR_py_operator(-1, c(2L, 2L), c(0, 0))       # d = 1, two terms without a source
  for (m in py_methods) expect_equal(BDR_py_propagate(op, 1, 1, 1e-14, 1e-10, m), exp(-1), tolerance = 1e-8)
  expect_equal(BDR_py_propagate(op, 1, 0, 1e-14, 1e-10, "scipy::dop853"), 1)       # no time passes
})

test_that("the SciPy methods give the same likelihood as the other methods", {
  skip_if_no_python()
  T <- 1.5
  nets <- list(hyb3 = hyb3_net(T, 1.0, 0.6), intro = intro_net(T, 0.7),
               hyb_sub = make_test_net(c(T, 1.1, 0.5, 0, 0), c("root", "hybridization", "subdivision", "tip", "tip"), c(1, 1, 2, 3, 3), c(2, 2, 3, 4, 5), T),
               tree = rand_tree_net(c(2, 1.6, 1.1, 0.7, 0.3), seed = 3))
  for (pars in list(pars_eq, pars_neq)) for (net in nets) {
    ref <- BDR_loglik_net(pars, BDR_test_pars2(8), net)
    expect_true(is.finite(ref))
    for (m in c("lsoda", py_methods)) {
      expect_lt(abs(BDR_loglik_net(pars, BDR_test_pars2(8), net, methode = m) - ref), 1e-7)
    }
  }
})

test_that("the SciPy methods agree with the other methods for the species model and with a missing species", {
  skip_if_no_python()
  net <- hyb3_net(1.5, 1.0, 0.6)
  ref <- BDR_loglik_net(pars_eq, BDR_test_pars2(8), net, dd_type = "species")
  for (m in py_methods) expect_lt(abs(BDR_loglik_net(pars_eq, BDR_test_pars2(8), net, methode = m, dd_type = "species") - ref), 1e-7)
  ref <- BDR_loglik_net(pars_eq, BDR_test_pars2(8), net, missnumspec = 2L)
  for (m in py_methods) expect_lt(abs(BDR_loglik_net(pars_eq, BDR_test_pars2(8), net, missnumspec = 2L, methode = m) - ref), 1e-7)
})

test_that("the SciPy methods also solve the equations of the conditioning", {
  skip_if_no_python()
  for (cond in 1:2) {
    for (net in list(stem_net(1.5), crown_net(1.5), hyb3_net(1.5, 1.0, 0.6))) {
      p2 <- BDR_test_pars2(8, cond = cond)
      ref <- BDR_loglik_net(pars_eq, p2, net, missnumspec = 1L)
      for (m in py_methods) expect_lt(abs(BDR_loglik_net(pars_eq, p2, net, missnumspec = 1L, methode = m) - ref), 1e-6)
    }
  }
})

test_that("BDR_loglik() accepts a SciPy method after the check of the network", {
  skip_if_no_python()
  net <- hyb3_net(1.5, 1.0, 0.6)
  p2 <- BDR_test_pars2(8)
  for (m in py_methods) expect_lt(abs(BDR_loglik(pars_eq, p2, net, methode = m) - BDR_loglik(pars_eq, p2, net)), 1e-7)
})
