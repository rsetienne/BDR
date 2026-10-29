# The solvers agree: Boost.odeint (C++), lsoda (deSolve) and the matrix exponential.

test_that("all methods give the same likelihood for networks with reticulations, equal and unequal rates", {
  T <- 1.5
  nets <- list(hyb3 = hyb3_net(T, 1.0, 0.6), intro = intro_net(T, 0.7), hyb_sub = make_test_net(c(T, 1.1, 0.5, 0, 0), c("root", "hybridization", "subdivision", "tip", "tip"), c(1, 1, 2, 3, 3), c(2, 2, 3, 4, 5), T))
  for (pars in list(pars_eq, pars_neq)) for (net in nets) {
    ll <- vapply(c("odeint::runge_kutta_fehlberg78", "odeint::runge_kutta_dopri5", "odeint::bulirsch_stoer", "lsoda", "analytical"),
                 function(m) bdr_loglik_net(pars, bdr_test_pars2(8), net, methode = m), 1)
    expect_true(all(is.finite(ll)))
    expect_lt(max(abs(ll - ll[1])), 1e-7)
  }
})

test_that("bdr_loglik is bdr_loglik_net after the check of the network", {
  net <- hyb3_net(1.5, 1.0, 0.6)
  expect_equal(bdr_loglik(pars_eq, bdr_test_pars2(8), net), bdr_loglik_net(pars_eq, bdr_test_pars2(8), net))
})

test_that("the pooled option of versions up to 0.3.3 is not available", {
  expect_error(bdr_loglik_net(pars_eq, bdr_test_pars2(6), hyb3_net(1.5, 1.0, 0.6), lineage_types = "pooled"), "not available")
})

test_that("a network that needs too many configurations of the types is refused with a message", {
  net <- rand_tree_net(c(4, 3.5, 3.2, 3, 2.8, 2.6, 2.4, 2.2, 2, 1.8, 1.6, 1.4), seed = 2)
  p2 <- c(bdr_test_pars2(4), nmax_cond = 4, max_tracked = 2)
  expect_error(bdr_loglik_net(pars_eq, p2, net), "max_tracked|max_conf")
})
