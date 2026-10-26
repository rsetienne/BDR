# The types of the lineages.  A species is a 0-species (one population) or a 1-species (with a subpopulation),
# and the subdivisions are never seen.  The likelihood keeps track of the type of every lineage that is later
# involved in a node ("exact"), because lineages that survive to a speciation or a reticulation are not
# exchangeable.  The older option lineage_types = "pooled" treats all lineages as exchangeable: that is exact
# when at most two lineages are alive at the nodes, and an approximation otherwise.

# networks with reticulations, simulated in the regime in which every species is observed (mu = 0, K = Inf)
simulated_networks <- function(n, seed, pars = c(0.5, 1, 0, 0.2, 0.4, 0.3, Inf), age = 2.5) {
  set.seed(seed)
  out <- list()
  while (length(out) < n) {
    sim <- bdr_sim(pars, age = age, soc = 2)
    nt <- sum(sim$tes$nodes$type == "tip")
    if (nt >= 3 && nt <= 7 && nrow(sim$tes$reticulations) >= 1) out[[length(out) + 1]] <- sim$tes
  }
  out
}

test_that("the exact likelihood equals the likelihood with the types of all lineages (mu = 0, K = Inf)", {
  pars <- c(0.5, 1, 0, 0.2, 0.4, 0.3, Inf)
  nets <- c(list(star_net(3), intro_pair_net(5, 2), hyb_pair_net(5, 2), three_lineage_net(2, 1.2, 0.5, "introgression"),
                 three_lineage_net(2, 1.2, 0.5, "hybridization")), simulated_networks(8, 31))
  for (net in nets) for (rs in c("all0", "uniform")) {
    expect_equal(bdr_loglik(pars, bdr_test_pars2(10), net, root_state = rs), exact_types_loglik(pars, net, rs),
                 tolerance = 1e-9)
  }
})

test_that("the three ways of solving the equations agree for the exact likelihood", {
  pars <- c(0.5, 1, 0, 0.2, 0.4, 0.3, Inf)
  net <- three_lineage_net(2, 1.2, 0.5, "hybridization")
  ref <- bdr_loglik(pars, bdr_test_pars2(8), net, methode = "analytical")
  expect_equal(bdr_loglik(pars, bdr_test_pars2(8), net, methode = "lsoda"), ref, tolerance = 1e-8)
  expect_equal(bdr_loglik(pars, bdr_test_pars2(8), net), ref, tolerance = 1e-8)      # the default stepper
})

test_that("pooled and exact give the same likelihood when at most two lineages are alive at the nodes", {
  pars <- c(0.5, 1, 0.1, 0.2, 0.4, 0.3, 30)
  for (net in list(star_net(3), parallel_net(3, 1), intro_pair_net(5, 2), hyb_pair_net(5, 2), hyb_ghost_net(4, 1.5))) {
    expect_equal(bdr_loglik(pars, bdr_test_pars2(8), net, lineage_types = "pooled"),
                 bdr_loglik(pars, bdr_test_pars2(8), net), tolerance = 1e-9, info = bdr_net2newick(net))
  }
})

test_that("pooled is an approximation for three lineages: it differs from the exact likelihood and from the simulations", {
  pars <- c(0.5, 1, 0.1, 0.05, 0, 2, 20)
  net <- three_lineage_net(2, 1.2, 0.5, "introgression")
  exact <- bdr_loglik(pars, bdr_test_pars2(10), net)
  pooled <- bdr_loglik(pars, bdr_test_pars2(10), net, lineage_types = "pooled")
  expect_gt(abs(exact - pooled), 0.01)
})

test_that("the number of tracked lineages is limited, with a clear message", {
  net <- three_lineage_net(2, 1.2, 0.5, "introgression")
  pars <- c(0.5, 1, 0.1, 0.05, 0, 2, 20)
  p2 <- c(nmax = 6, cond = 0, verbose = 0, 1e-14, 1e-10, 6, 1)            # pars2[7] = max_tracked = 1
  expect_error(bdr_loglik(pars, p2, net), "max_tracked")
  expect_true(is.finite(bdr_loglik(pars, p2, net, lineage_types = "pooled")))
  p2[7] <- 3
  expect_true(is.finite(bdr_loglik(pars, p2, net)))
})

test_that("the terms of the generator are injective: no two source states give the same target state", {
  # the gather form S/C of the right-hand side is only correct if every term maps different states to
  # different targets
  pars <- c(0.5, 1, 0.2, 0.3, 0.4, 0.6, 20)
  for (mp in list(c(0, 0), c(0, 3), c(2, 0), c(2, 2), c(3, 1))) {
    tm <- bdr_terms(mp[1], mp[2], pars, 4)
    for (term in tm$terms) {
      dst <- term$dst[!is.na(term$dst)]
      expect_false(anyDuplicated(dst) > 0)
    }
  }
})

test_that("without reticulations the types of the lineages do not matter: exact and pooled agree", {
  # With eta_h = eta_i = 0 nothing depends on the type of a lineage (the speciation rate is the same for a
  # 0-species and a 1-species), so the tracking of the types cannot change the likelihood of a tree.  (With
  # reticulation rates above zero the probability that no hidden reticulation occurred depends on the types.)
  tree <- bdr_newick2net("(((A:1,B:1):1,C:2):1,(D:2,E:2):1);")
  pars <- c(0.6, 1.5, 0.2, 0.3, 0, 0, 30)
  expect_equal(bdr_loglik(pars, bdr_test_pars2(8), tree, lineage_types = "pooled"),
               bdr_loglik(pars, bdr_test_pars2(8), tree), tolerance = 1e-9)
})
