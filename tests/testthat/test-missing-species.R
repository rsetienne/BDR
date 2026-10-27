# Missing species (missnumspec > 0): a missing species can be a 0-species or a 1-species at the present.
# Version 0.2.9 and earlier counted only the final states in which all missing species were 0-species.

# crown tree with three tips: the root (age `age`) has a tip and a speciation node (age t1) with two tips
tree3_net <- function(age, t1) {
  make_test_net(c(age, t1, 0, 0, 0), c("root", "speciation", "tip", "tip", "tip"),
                rbind(c(1, 2), c(1, 5), c(2, 3), c(2, 4)), age)
}

test_that("without reticulations the types cannot matter, so missing species do not depend on lambda_s and mu_s", {
  for (net in list(star_net(3), tree3_net(3, 1.2))) {
    for (K in c(Inf, 15)) {
      p_plain <- c(0.5, 0,   0.1, 0,   0, 0, K)     # no subdivision at all: only 0-species
      p_types <- c(0.5, 1.3, 0.1, 0.7, 0, 0, K)     # many 1-species, but they do nothing
      p_slow  <- c(0.5, 4,   0.1, 0.02, 0, 0, K)    # mostly 1-species
      for (m in 0:2) {
        ref <- bdr_loglik(p_plain, bdr_test_pars2(12), net, missnumspec = m)
        expect_true(is.finite(ref))
        expect_equal(bdr_loglik(p_types, bdr_test_pars2(12), net, missnumspec = m), ref, tolerance = 1e-8)
        expect_equal(bdr_loglik(p_slow,  bdr_test_pars2(12), net, missnumspec = m), ref, tolerance = 1e-8)
      }
    }
  }
})

test_that("missing species can have a subpopulation: all methods and root states agree", {
  net <- tree3_net(3, 1.2)
  pars <- c(0.6, 1.5, 0.15, 0.5, 0.8, 1.0, Inf)
  for (m in 1:2) {
    ref <- bdr_loglik(pars, bdr_test_pars2(10), net, missnumspec = m, methode = "analytical")
    expect_equal(bdr_loglik(pars, bdr_test_pars2(10), net, missnumspec = m), ref, tolerance = 1e-7)
    expect_equal(bdr_loglik(pars, bdr_test_pars2(10), net, missnumspec = m, methode = "lsoda"), ref, tolerance = 1e-7)
    expect_true(is.finite(bdr_loglik(pars, bdr_test_pars2(10), net, missnumspec = m, root_state = "uniform")))
  }
  # with cond = 2 the total number of species is S + m, whatever their types (a finite carrying capacity keeps
  # the conditioning process small)
  pars_k <- replace(pars, 7, 12)
  expect_true(is.finite(bdr_loglik(pars_k, c(nmax = 10, cond = 2, verbose = 0), net, missnumspec = 2)))
})

test_that("with reticulations the likelihood of a star network with missing species matches simulations", {
  skip_on_cran()
  # Full process, unconditioned. Of the M extant species two are drawn at random (the sampled species); the others
  # are the M - 2 missing species. The network of the two sampled species is a star (two tips joined at the root,
  # no reticulation visible) with a probability that depends on the number of missing species, and that
  # probability is the likelihood of the star network with missnumspec = M - 2.
  pars <- c(0.6, 1.5, 0.2, 0.6, 0.8, 1.0, Inf); age <- 1.2; nsim <- 20000; mmax <- 2
  set.seed(31)
  cnt <- numeric(mmax + 1)
  for (i in seq_len(nsim)) {
    g <- bdr_sim_once(pars, age, 2)
    if (is.null(g)) next
    tips <- which(g$nodes$type == "tip"); M <- length(tips)
    if (M < 2 || M - 2 > mmax) next
    keep <- tips[sample.int(M, 2)]
    g$nodes$type[setdiff(tips, keep)] <- "extinct"
    if (is_star(bdr_make_net(g, age, extant_only = TRUE))) cnt[M - 2 + 1] <- cnt[M - 2 + 1] + 1
  }
  p <- cnt / nsim; se <- sqrt(p * (1 - p) / nsim)
  for (m in 0:mmax) {
    lik <- exp(bdr_loglik(pars, bdr_test_pars2(14), star_net(age), missnumspec = m))
    expect_lt(abs(lik - p[m + 1]), 4 * se[m + 1])
  }
  # the rule of version 0.2.9 (all missing species are 0-species) was 30 to 60 percent too low for m >= 1:
  # its value is the part of the likelihood in which no missing species has a subpopulation, which is smaller
  expect_gt(exp(bdr_loglik(pars, bdr_test_pars2(14), star_net(age), missnumspec = 1)), 0.075)
})
