# Without hybridization and introgression the network likelihood must equal the
# standard DDD likelihood (phylogeny likelihood, cond = 0).  Subdivision and
# subpopulation extinction are switched ON: they are invisible when nothing
# depends on the type of a lineage, so they must cancel exactly.

test_that("network likelihood equals the DDD likelihood when there are no reticulations", {
  set.seed(5)
  ntested <- 0
  for (i in 1:15) {
    la <- runif(1, 0.3, 0.8); mu <- runif(1, 0.05, 0.3)
    K <- sample(c(15, 25, 1e6), 1)
    pars <- c(la, runif(1, 0.2, 2), mu, runif(1, 0.05, 0.5), 0, 0, K)
    sim <- bdr_sim(pars, age = 4)
    if (sum(sim$tes$nodes$type == "tip") > 7) next
    ref <- ref_dd_loglik(la, mu, K, sim$brts, nmax = 8)
    expect_equal(bdr_loglik(pars, bdr_test_pars2(8), sim$tes), ref, tolerance = 1e-7)
    expect_equal(bdr_loglik(pars, bdr_test_pars2(8), sim$tes, root_state = "uniform"),
                 ref, tolerance = 1e-7)
    ntested <- ntested + 1
    if (ntested == 5) break
  }
  expect_gte(ntested, 3)
})

test_that("a stem network (one root branch) is supported", {
  net <- make_test_net(c(3, 2, 1, 0, 0, 0), c("root", "speciation", "speciation", "tip", "tip", "tip"),
                       rbind(c(1, 2), c(2, 3), c(2, 4), c(3, 5), c(3, 6)), 3)
  ll <- bdr_loglik(c(0.5, 0, 0.1, 0, 0, 0, 1e6), bdr_test_pars2(12), net)
  expect_true(is.finite(ll))
})
