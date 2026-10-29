# The conditioning of the likelihood (cond = 1: both crown lineages have extant descendants, or the stem survives;
# cond = 2: and the number of extant species is S + missnumspec).  The probability of the conditioning event is computed
# for the process of species numbers, with the ancestry of the crown lineages (a hybrid descends from both of its parents).

cond_p <- function(pars, age, soc, M, cond, nmax = 12) {
  exp(bdr_cond_logprob(pars, age, soc, S = M, missnumspec = 0, nmax = nmax, cond = cond, root_state = "all0",
                       methode = "odeint::runge_kutta_fehlberg78"))
}

test_that("without subdivisions the probability of survival is known: extinction and hybridization only", {
  mu <- 0.2; eh <- 0.4; T <- 1.7
  pars <- c(0.5, 0, mu, 0.3, eh, 0.3, 10)
  # stem: one species, survives if it does not go extinct
  expect_equal(cond_p(pars, T, 1, 1, 1), exp(-mu * T), tolerance = 1e-6)
  # crown: both lineages must have extant descendants: neither goes extinct nor do they hybridize, or they hybridize at
  # time s (rate eh) and the hybrid (descended from both) survives
  pcrown <- exp(-(2 * mu + eh) * T) + integrate(function(s) eh * exp(-(2 * mu + eh) * s) * exp(-mu * (T - s)), 0, T)$value
  expect_equal(cond_p(pars, T, 2, 1, 1), pcrown, tolerance = 1e-6)
  # an introgression changes nothing for the survival
  expect_equal(cond_p(replace(pars, 6, 0), T, 2, 1, 1), pcrown, tolerance = 1e-6)
})

test_that("the probabilities of surviving with M species add up to the probability of surviving", {
  pars <- c(0.8, 1.0, 0.2, 0.3, 0.2, 0.2, 4)                      # K = 4: at most 4 subpopulations, so M <= 4 (M = 1 is possible for a crown: a hybrid)
  for (soc in 1:2) {
    p1 <- cond_p(pars, 1.5, soc, 1, 1, nmax = 12)
    p2 <- sum(vapply(1:6, function(M) cond_p(pars, 1.5, soc, M, 2, nmax = 12), 1))
    expect_equal(p2, p1, tolerance = 1e-5)
  }
})

test_that("the conditioned likelihood is the unconditioned likelihood divided by the probability of the conditioning event", {
  mu <- 0.2; eh <- 0.4; ei <- 0.3; T <- 1.7
  pars <- c(0.5, 0, mu, 0.3, eh, ei, 10)
  net <- crown_net(T)
  l0 <- bdr_loglik(pars, bdr_test_pars2(6, cond = 0), net)
  expect_equal(l0, -(2 * mu + eh + ei) * T, tolerance = 1e-8)
  pcrown <- exp(-(2 * mu + eh) * T) + integrate(function(s) eh * exp(-(2 * mu + eh) * s) * exp(-mu * (T - s)), 0, T)$value
  expect_equal(bdr_loglik(pars, bdr_test_pars2(6, cond = 1), net), l0 - log(pcrown), tolerance = 1e-6)
  # cond = 2: two extant species and a crown that survives: the probability is that of the state (n0 = 2) of the chain
  # without births: neither crown lineage goes extinct and they do not hybridize
  expect_equal(bdr_loglik(pars, bdr_test_pars2(6, cond = 2), net), l0 - log(exp(-(2 * mu + eh) * T)), tolerance = 1e-6)
})

test_that("the conditioning probabilities are the frequencies of survival in simulations", {
  skip_on_cran()
  sets <- list(list(pars = pars_eq, T = 1.5), list(pars = pars_neq, T = 1.2), list(pars = c(0.8, 1.0, 0.2, 0.3, 0.2, 0.2, 6), T = 2))
  set.seed(5)
  for (tt in sets) for (soc in 1:2) {
    nsim <- 4000; surv <- 0; cnt <- integer(0)
    for (i in seq_len(nsim)) {
      net <- sim_extant_net(tt$pars, tt$T, soc)
      if (is.null(net)) next
      surv <- surv + 1; cnt <- c(cnt, net_counts(net)["tips"])
    }
    p <- surv / nsim
    expect_lt(abs(p - cond_p(tt$pars, tt$T, soc, 1, 1)) / sqrt(p * (1 - p) / nsim), 4)
    M <- 3; pM <- sum(cnt == M) / nsim
    expect_lt(abs(pM - cond_p(tt$pars, tt$T, soc, M, 2)) / sqrt(pM * (1 - pM) / nsim + 1e-12), 4)
  }
})
