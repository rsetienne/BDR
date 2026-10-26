# Reticulations in a reconstructed network, compared with exact densities.
# The subdivisions are not seen.  A reticulation is placed at its own age on the lineages of the species that take
# part in it, and the likelihood integrates over the unknown time between the subdivision and the reticulation.
# In the regime lambda = mu = 0 (K = Inf) the density of a small network follows from the generative rules as a
# small continuous-time Markov chain with killing, derived independently of the master equation used in bdr_loglik.

# The types (A, B) of the two lineages: states 00, 01, 10, 11.  Subdivision a (0 -> 1), loss of the
# subpopulation mus (1 -> 0).  A visible hybridization or introgression of the pair (11) is a kill.
chain_two <- function(a, mus, kill) {
  G <- matrix(0, 4, 4)
  for (e in list(c(1, 2, a), c(1, 3, a), c(2, 1, mus), c(2, 4, a), c(3, 1, mus), c(3, 4, a), c(4, 2, mus), c(4, 3, mus))) G[e[1], e[2]] <- e[3]
  diag(G) <- -rowSums(G) - c(0, 0, 0, kill)
  G
}
# density of an introgression at age tr between the two crown lineages, both of which continue
exact_introgression <- function(a, mus, ci, ch, age, tr) {
  G <- chain_two(a, mus, ci + ch)
  v <- c(1, 0, 0, 0) %*% expm_dense(G, age - tr)       # the types at the time of the introgression, without any reticulation before
  z <- v[4] * ci                                        # both are 1-species; the introgression happens
  sum(c(z, 0, 0, 0) %*% expm_dense(G, tr))              # afterwards both are 0-species and no reticulation happens
}
# density of a hybridization at age th between the two crown lineages, both of which continue
exact_hybridization <- function(a, mus, ci, ch, age, th) {
  G <- chain_two(a, mus, ci + ch)
  v <- c(1, 0, 0, 0) %*% expm_dense(G, age - th)
  z <- v[4] * ch
  # afterwards three species (the two parents and the hybrid), all 0-species; j = number of 1-species
  G3 <- matrix(0, 4, 4)
  for (j in 0:3) {
    if (j < 3) G3[j + 1, j + 2] <- a * (3 - j)
    if (j > 0) G3[j + 1, j] <- mus * j
    G3[j + 1, j + 1] <- -(if (j < 3) a * (3 - j) else 0) - mus * j - (ci + ch) * choose(j, 2)
  }
  z * sum(expm_dense(G3, th)[1, ])
}

test_that("an introgression between two lineages that continue matches the exact density", {
  for (cfg in list(c(0.4, 0, 0.5, 0.2), c(0.4, 0.2, 0.5, 0.1), c(0.1, 0.2, 0.9, 0.3), c(1.2, 0.3, 0.05, 0.6))) {
    for (net in list(intro_pair_net(5, 2), intro_pair_net(6, 4.5))) {
      age <- net$age; tr <- net$nodes$age[net$nodes$type == "introgression"]
      ll <- bdr_loglik(c(0, cfg[1], 0, cfg[2], cfg[4], cfg[3], Inf), bdr_test_pars2(4), net)
      expect_equal(ll, log(exact_introgression(cfg[1], cfg[2], cfg[3], cfg[4], age, tr)), tolerance = 1e-9)
    }
  }
})

test_that("a hybridization between two lineages that continue matches the exact density", {
  for (cfg in list(c(0.4, 0, 0.5, 0.2), c(0.4, 0.2, 0.5, 0.1), c(0.1, 0.2, 0.9, 0.3), c(1.2, 0.3, 0.05, 0.6))) {
    for (net in list(hyb_pair_net(5, 2), hyb_pair_net(6, 4.5))) {
      age <- net$age; th <- net$nodes$age[net$nodes$type == "hybridization"]
      ll <- bdr_loglik(c(0, cfg[1], 0, cfg[2], cfg[4], cfg[3], Inf), bdr_test_pars2(4), net)
      expect_equal(ll, log(exact_hybridization(cfg[1], cfg[2], cfg[3], cfg[4], age, th)), tolerance = 1e-9)
    }
  }
})

test_that("the example networks are the networks of the exact densities", {
  p <- c(0, 0.4, 0, 0.2, 0.3, 0.5, Inf)
  expect_equal(bdr_loglik(p, bdr_test_pars2(4), bdr_example_network_fig1_left(5, 2)),
               bdr_loglik(p, bdr_test_pars2(4), hyb_pair_net(5, 2)))
  expect_equal(bdr_loglik(p, bdr_test_pars2(4), bdr_example_network_introgression(5, 2)),
               bdr_loglik(p, bdr_test_pars2(4), intro_pair_net(5, 2)))
})

test_that("the likelihood has an interior maximum in the reticulation rate and does not diverge for large rates", {
  # A reticulation between two lineages that continue does not claim that the subdivision and the reticulation
  # coincide: the likelihood integrates over the waiting time.  For a very large rate the pair of 1-species would
  # have reticulated long before the observed event, so the likelihood levels off; it does not grow without bound.
  for (net in list(intro_pair_net(5, 2), hyb_pair_net(5, 2))) {
    isi <- any(net$nodes$type == "introgression")
    ll <- function(eta) bdr_loglik(c(0.3, 1, 0.1, 0.1, if (isi) 0 else eta, if (isi) eta else 0, 30), bdr_test_pars2(6), net)
    etas <- 10^seq(-2, 2, length.out = 13)
    lls <- vapply(etas, ll, 0)
    imax <- which.max(lls)
    expect_gt(imax, 1); expect_lt(imax, length(etas))               # an interior maximum
    expect_lt(ll(100), max(lls) - 0.5)
    expect_lt(ll(0.01), max(lls) - 2)
    expect_lt(abs(ll(1e4) - ll(100)), 0.5)                          # no divergence
  }
})

test_that("a network with a reticulation has zero likelihood when the reticulation rates are zero", {
  hyb <- hyb_pair_net(5, 2); intro <- intro_pair_net(5, 2)
  expect_equal(bdr_loglik(c(0, 0.4, 0, 0.2, 0, 0.3, Inf), bdr_test_pars2(4), hyb), -Inf)    # eta_h = 0
  expect_equal(bdr_loglik(c(0, 0.4, 0, 0.2, 0.3, 0, Inf), bdr_test_pars2(4), intro), -Inf)  # eta_i = 0
  expect_equal(bdr_loglik(c(0, 0, 0, 0.2, 0.3, 0.3, Inf), bdr_test_pars2(4), intro), -Inf)  # no subdivision
  expect_equal(bdr_loglik(c(0, 0, 0, 0.2, 0.3, 0.3, Inf), bdr_test_pars2(4), hyb), -Inf)
})

test_that("an introgression needs two branches of length zero", {
  # the branch from the root to the introgression node has a positive length: that parent has no extant descendants
  net <- make_test_net(c(5, 3, 2, 2, 0, 0), c("root", "speciation", "attachment", "introgression", "tip", "tip"),
                       rbind(c(1, 2), c(1, 4), c(2, 5), c(2, 3), c(3, 6), c(3, 4)), 5)
  expect_error(bdr_loglik(c(0.5, 1, 0.2, 0.2, 0.5, 0.5, 40), bdr_test_pars2(6), net), "length zero")
  expect_error(bdr_network_check(net), "length zero")
})

test_that("a branch of length zero must start on a lineage and end in a reticulation node", {
  # the root is the parent of a branch of length zero
  net <- make_test_net(c(5, 5, 0, 0), c("root", "hybridization", "tip", "tip"), rbind(c(1, 2), c(1, 2), c(2, 3)), 5)
  expect_error(bdr_network_check(net))
  # a branch of length zero that does not end in a reticulation node
  net2 <- make_test_net(c(5, 3, 3, 0, 0), c("root", "speciation", "speciation", "tip", "tip"),
                        rbind(c(1, 2), c(1, 5), c(2, 3), c(2, 4), c(3, 4)), 5)
  expect_error(bdr_network_check(net2))
})
