# Visible reticulations with hidden lineages: for a class of networks with continuous
# node times, the integral of the likelihood over the node times must equal the frequency
# of the class among unconditioned simulations.
#
# Labelling convention (as in DDD): the likelihood is the density of ONE labelled
# configuration.  A class whose two crown lineages are indistinguishable (symmetric
# class) has multiplicity 1; a class in which they are distinguishable arises from two
# labelled configurations, so its frequency is 2 x the likelihood integral.  This factor
# depends on the shape of the network only and does not affect maximum likelihood.

test_that("two ghost parents: both crown lineages hybridize into one species and then die", {
  skip_on_cran()
  pars <- c(0.3, 2, 0.5, 0.05, 1.5, 0, 8); age <- 2; nq <- 20; h <- age / nq
  lik <- sum(vapply((seq_len(nq) - 0.5) * h, function(t)
    exp(bdr_loglik(pars, bdr_test_pars2(12), parallel_net(age, t))), 0)) * h
  sim <- class_freq_sim(is_parallel, pars, age, nsim = 40000, seed = 71)
  expect_lt(abs(sim$p - lik), 4 * sim$se)
})

test_that("introgression between two crown lineages: both subpopulations visible, no new species", {
  skip_on_cran()
  # The class: both crown lineages have a (visible) subdivision node and the two subpopulation branches
  # end in one introgression node.  Node times: the two subdivisions (ages t1, t2) and the introgression
  # (age tr < min(t1, t2)).  The simulated outcomes are labelled (species 1 and 2), so the frequency of
  # the class is the integral of the likelihood over the full square of (t1, t2).
  pars <- c(0.2, 2, 0.4, 0.1, 0, 1.5, 8); age <- 2; nq <- 6; h <- age / nq
  lik <- 0
  for (t1 in (seq_len(nq) - 0.5) * h) for (t2 in (seq_len(nq) - 0.5) * h) {
    hr <- min(t1, t2) / nq
    for (tr in (seq_len(nq) - 0.5) * hr)
      lik <- lik + exp(bdr_loglik(pars, bdr_test_pars2(8), intro_pair_net(age, max(t1, t2), min(t1, t2), tr))) * hr * h * h
  }
  sim <- class_freq_sim(is_intro_pair, pars, age, nsim = 40000, seed = 99)
  # coarse 3-dimensional quadrature (6 points per axis underestimates by about 1.5%): 5% allowance
  expect_lt(abs(sim$p - lik), 4 * sim$se + 0.05 * lik)
})
