# Classes of networks with continuous node times: the integral of the likelihood over the node times must equal
# the frequency of the class among unconditioned simulations.  This checks the likelihood (with the hidden
# subdivisions integrated out) against the simulator, which generates the subdivisions explicitly.
#
# Labeling convention (as in DDD): the likelihood is the density of ONE labeled configuration.  A class whose
# two crown lineages are indistinguishable (a symmetric class) has multiplicity 1; a class in which they are
# distinguishable arises from several labeled configurations, so its frequency is the multiplicity times the
# likelihood integral.  The multiplicity depends on the shape of the network only and does not affect maximum
# likelihood.

midpoints <- function(lo, hi, n) lo + (seq_len(n) - 0.5) * (hi - lo) / n
integral_1d <- function(f, age, nq = 20) sum(vapply(midpoints(0, age, nq), f, 0)) * age / nq
integral_2d <- function(f, age, nq = 10) {                      # over the times t1 in (0, age) and tr in (0, t1)
  s <- 0
  for (t1 in midpoints(0, age, nq)) for (tr in midpoints(0, t1, nq)) s <- s + f(t1, tr) * (t1 / nq) * (age / nq)
  s
}

test_that("two ghost parents: both crown lineages hybridize into one species and then die", {
  skip_on_cran()
  pars <- c(0.3, 2, 0.5, 0.05, 1.5, 0, 8); age <- 2
  lik <- integral_1d(function(t) exp(bdr_loglik(pars, bdr_test_pars2(12), parallel_net(age, t))), age)
  sim <- class_freq_sim(is_parallel, pars, age, nsim = 40000, seed = 71)
  expect_lt(abs(sim$p - lik), 4 * sim$se)
})

test_that("introgression between two crown lineages that continue: no new species, no waiting time implied", {
  skip_on_cran()
  pars <- c(0.3, 2, 0.5, 0.05, 1.5, 1.5, 8); age <- 2
  lik <- integral_1d(function(t) exp(bdr_loglik(pars, bdr_test_pars2(10), intro_pair_net(age, t))), age)
  sim <- class_freq_sim(is_intro_pair, pars, age, nsim = 40000, seed = 11)
  expect_lt(abs(sim$p - lik), 4 * sim$se)
})

test_that("hybridization between two crown lineages that continue", {
  skip_on_cran()
  pars <- c(0.3, 2, 0.5, 0.05, 1.5, 1.5, 8); age <- 2
  lik <- integral_1d(function(t) exp(bdr_loglik(pars, bdr_test_pars2(10), hyb_pair_net(age, t))), age)
  sim <- class_freq_sim(is_hyb_pair, pars, age, nsim = 40000, seed = 12)
  expect_lt(abs(sim$p - lik), 4 * sim$se)
})

test_that("hybridization between a lineage that continues and a ghost parent (multiplicity 2)", {
  skip_on_cran()
  pars <- c(0.3, 2, 0.5, 0.05, 1.5, 1.5, 8); age <- 2
  lik <- integral_1d(function(t) exp(bdr_loglik(pars, bdr_test_pars2(10), hyb_ghost_net(age, t))), age)
  sim <- class_freq_sim(is_hyb_ghost, pars, age, nsim = 40000, seed = 13)
  expect_lt(abs(sim$p - 2 * lik), 4 * sim$se)
})

test_that("introgression among three lineages: the types of the lineages are not exchangeable (multiplicity 4)", {
  skip_on_cran()
  # Lineage 1 speciates (age t1) and one of its daughters introgresses with lineage 2 (age tr < t1).  Which
  # lineages are 1-species at the introgression depends on their history, so the exact tracking of the types
  # matters: the pooled approximation differs from the exact likelihood (and from the simulations) here.
  pars <- c(0.5, 1, 0.1, 0.05, 0, 2, 20); age <- 2
  f <- function(lt) 4 * integral_2d(function(t1, tr) exp(bdr_loglik(pars, bdr_test_pars2(10), three_lineage_net(age, t1, tr),
                                                                    lineage_types = lt)), age)
  lik <- f("exact"); pooled <- f("pooled")
  sim <- class_freq_sim(function(net) is_three_lineage(net, "introgression"), pars, age, nsim = 40000, seed = 21)
  expect_lt(abs(sim$p - lik), 4 * sim$se + 0.03 * lik)                  # the grid of 10 x 10 points is coarse
  expect_gt(abs(pooled - lik) / lik, 0.05)                              # the exchangeable treatment is off by 14%
})
