# Conditioning (cond = 1 and cond = 2 of DDD).

test_that("without reticulations the probability of survival equals the formula of DDD", {
  # K = 10, 12 keeps the truncation identical in both computations
  for (cfg in list(c(0.5, 0.2, 12, 3), c(0.8, 0.5, 10, 4))) {
    pars <- c(cfg[1], 1.5, cfg[2], 0.3, 0, 0, cfg[3])      # subdivision and subpopulation extinction on
    for (soc in 1:2) {
      pc <- ref_dd_probsc(cfg[1], cfg[2], cfg[3], cfg[4], 15, soc)
      expect_equal(exp(bdr_cond_logprob(pars, cfg[4], soc, S = 3, missnumspec = 0, nmax = 15, cond = 1)),
                   sum(pc), tolerance = 1e-8)
      for (M in 3:4) {
        expect_equal(exp(bdr_cond_logprob(pars, cfg[4], soc, S = M, missnumspec = 0, nmax = 15, cond = 2)),
                     pc[M - soc + 1], tolerance = 1e-8)
      }
    }
  }
})

test_that("the restricted state spaces equal the full four-class computation", {
  full <- function(pars, age, soc, rs, cond, M = 3) {
    sol <- bdr_cond_solve(pars, age, soc, 12, rs, 1e-14, 1e-10, 1:4)
    p <- sol$p; tb <- sol$tb; Ntot <- rowSums(tb); allext <- Ntot == 0; Aext <- tb[, 2] == 0 & tb[, 4] == 0
    if (soc == 2) { if (cond == 1) 1 - 2 * sum(p[Aext]) + sum(p[allext]) else sum(p[Ntot == M]) - 2 * sum(p[Aext & Ntot == M]) }
    else { if (cond == 1) 1 - sum(p[allext]) else sum(p[Ntot == M]) }
  }
  for (cs in list(list(c(0.5, 1, 0.4, 0.3, 0.6, 0.4, 8), 1, "all0"), list(c(0.5, 1, 0.4, 0.3, 0.6, 0.4, 8), 1, "uniform"),
                  list(c(0.5, 1, 0.4, 0.3, 0, 0, 8), 2, "all0"), list(c(0.5, 1, 0.4, 0.3, 0, 0, 8), 2, "uniform"),
                  list(c(0.5, 0, 0.4, 0.3, 0.6, 0.4, 8), 2, "all0"))) {
    for (cond in 1:2) {
      expect_equal(exp(suppressWarnings(          # masstol = 0: always the maximal truncation (rounding noise would warn)
                         bdr_cond_logprob(cs[[1]], 3, cs[[2]], S = 3, missnumspec = 0, nmax = 12, cond = cond,
                                          root_state = cs[[3]], masstol = 0))),
                   full(cs[[1]], 3, cs[[2]], cs[[3]], cond), tolerance = 1e-8)
    }
  }
})

test_that("the conditioned likelihood is the likelihood divided by the probability of the event", {
  net <- bdr_example_network_fig1_left(); pars <- c(0.4, 0.3, 0.1, 0.1, 0.3, 0.3, 12)
  ll0 <- bdr_loglik(pars, c(nmax = 10, cond = 0, verbose = 0), net)
  for (cond in 1:2) {
    ln <- bdr_cond_logprob(pars, net$age, 2, S = 3, missnumspec = 0, nmax = 10, cond = cond)
    expect_equal(bdr_loglik(pars, c(nmax = 10, cond = cond, verbose = 0), net), ll0 - ln, tolerance = 1e-9)
  }
  # conditioning on survival makes a given network more likely
  expect_gt(bdr_loglik(pars, c(nmax = 10, cond = 1, verbose = 0), net), ll0)
  # the number of species and missing species are taken into account
  expect_true(is.finite(bdr_loglik(pars, c(nmax = 10, cond = 2, verbose = 0), net, missnumspec = 2)))
  expect_true(is.finite(bdr_loglik(pars, c(nmax = 10, cond = 1, verbose = 0), net, root_state = "uniform")))
})

test_that("cond = 3 and invalid values are rejected", {
  net <- star_net(3); pars <- c(0.4, 0.3, 0.1, 0.1, 0.3, 0.3, 12)
  expect_error(bdr_loglik(pars, c(nmax = 6, cond = 3, verbose = 0), net), "not implemented")
  expect_error(bdr_loglik(pars, c(nmax = 6, cond = 7, verbose = 0), net), "not implemented")
})

test_that("conditioning on a stem works", {
  net <- make_test_net(c(3, 2, 0, 0), c("root", "speciation", "tip", "tip"), rbind(c(1, 2), c(2, 3), c(2, 4)), 3)
  pars <- c(0.5, 0.5, 0.2, 0.2, 0.2, 0.2, 12)
  l0 <- bdr_loglik(pars, c(nmax = 11, cond = 0, verbose = 0), net)
  l1 <- bdr_loglik(pars, c(nmax = 11, cond = 1, verbose = 0), net)
  expect_gt(l1, l0); expect_lt(l1 - l0, 5)
})

test_that("bdr_ML runs with conditioning", {
  skip_on_cran()
  set.seed(7)
  for (i in 1:50) {
    sim <- bdr_sim(c(0.5, 1, 0.2, 0.2, 0, 0, 8), age = 4)
    nt <- sum(sim$tes$nodes$type == "tip")
    if (nt >= 4 && nt <= 6) break
  }
  fixed <- c(1, 0.2, 0.2, 0, 0, 8)
  ll0 <- bdr_loglik(c(0.3, fixed), c(nmax = 8, cond = 1, verbose = 0), sim$tes)
  utils::capture.output(res <- bdr_ML(sim$tes, initparsopt = 0.3, idparsopt = 1, parsfix = fixed, nmax = 8, cond = 1,
                                      tol = c(1e-2, 1e-2, 1e-3), maxiter = 60))
  expect_equal(res$conv, 0)
  expect_gte(res$loglik, ll0 - 1e-8)
})

# ---------------------------------------------------------------------------
# Truncation of the conditioning process: a warning, and a limit of its own (nmax_cond)
# ---------------------------------------------------------------------------
test_that("a warning is given when the truncation of the conditioning process loses probability mass", {
  # K = 100 allows many species; the conditioning process is cut at nmax + S = 5 + 3 species
  pars <- c(0.5, 1, 0.2, 0.2, 0.3, 0.4, 100)
  expect_warning(bdr_cond_logprob(pars, 3, 2, S = 3, missnumspec = 0, nmax = 5, cond = 1), class = "bdr_cond_truncation")
  w <- tryCatch(bdr_cond_logprob(pars, 3, 2, S = 3, missnumspec = 0, nmax = 5, cond = 1), warning = function(w) w)
  expect_match(conditionMessage(w), "nmax_cond")
  expect_gt(w$lost, 1e-3)                                   # the lost mass is part of the condition
  # the same through the likelihood
  expect_warning(bdr_loglik(pars, c(nmax = 6, cond = 1, verbose = 0), bdr_example_network_fig1_left()),
                 class = "bdr_cond_truncation")
  # no warning when the process cannot exceed the limit (K = 8: at most 9 species) or when cond = 0
  pars8 <- c(0.5, 1, 0.2, 0.2, 0.3, 0.4, 8)
  expect_no_warning(bdr_cond_logprob(pars8, 3, 2, S = 3, missnumspec = 0, nmax = 6, cond = 1))
  expect_no_warning(bdr_loglik(pars, c(nmax = 6, cond = 0, verbose = 0), bdr_example_network_fig1_left()))
})

test_that("the conditioning has its own limit nmax_cond, which defaults to nmax", {
  net <- bdr_example_network_fig1_left(); pars <- c(0.4, 0.3, 0.1, 0.1, 0.3, 0.3, 12)
  ll0 <- bdr_loglik(pars, c(nmax = 6, cond = 0, verbose = 0), net)
  # nmax_cond = 11 covers K + 1 = 13 species (S = 3), nmax = 6 is enough for the likelihood
  l_sep <- bdr_loglik(pars, c(nmax = 6, cond = 1, verbose = 0, abstolint = 1e-14, reltolint = 1e-10, nmax_cond = 11), net)
  expect_equal(l_sep, ll0 - bdr_cond_logprob(pars, net$age, 2, S = 3, missnumspec = 0, nmax = 11, cond = 1), tolerance = 1e-9)
  # default: nmax_cond = nmax
  expect_warning(l_def <- bdr_loglik(pars, c(nmax = 6, cond = 1, verbose = 0), net), class = "bdr_cond_truncation")
  expect_warning(l_exp <- bdr_loglik(pars, c(nmax = 6, cond = 1, verbose = 0, abstolint = 1e-14, reltolint = 1e-10, nmax_cond = 6), net),
                 class = "bdr_cond_truncation")
  expect_equal(l_def, l_exp)
  expect_false(isTRUE(all.equal(l_def, l_sep, tolerance = 1e-6)))     # the truncation matters
  # increasing nmax_cond moves the result towards the converged value
  l_mid <- suppressWarnings(bdr_loglik(pars, c(nmax = 6, cond = 1, verbose = 0, abstolint = 1e-14, reltolint = 1e-10, nmax_cond = 8), net))
  expect_lt(abs(l_mid - l_sep), abs(l_def - l_sep))
})

test_that("bdr_ML reports the truncation of the conditioning once and accepts nmax_cond", {
  skip_on_cran()
  set.seed(7)
  for (i in 1:50) {
    sim <- bdr_sim(c(0.5, 1, 0.2, 0.2, 0, 0, 100), age = 3)
    nt <- sum(sim$tes$nodes$type == "tip")
    if (nt >= 4 && nt <= 6) break
  }
  fixed <- c(1, 0.2, 0.2, 0, 0, 100)
  nwarn <- 0; msgs <- character(0)
  withCallingHandlers(
    utils::capture.output(res <- bdr_ML(sim$tes, initparsopt = 0.3, idparsopt = 1, parsfix = fixed, nmax = 6, cond = 1,
                                        tol = c(1e-2, 1e-2, 1e-3), maxiter = 40)),
    warning = function(w) { nwarn <<- nwarn + 1; msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_equal(nwarn, 1)                                     # many evaluations lose mass: one summary
  expect_match(msgs, "nmax_cond")
  expect_equal(res$conv, 0)
  # with a sufficient nmax_cond for K = 8 there is no warning
  expect_no_warning(utils::capture.output(bdr_ML(sim$tes, initparsopt = 0.3, idparsopt = 1,
                                                 parsfix = c(1, 0.2, 0.2, 0, 0, 8), nmax = 6, nmax_cond = 10, cond = 1,
                                                 tol = c(1e-2, 1e-2, 1e-3), maxiter = 40)))
})

# ---------------------------------------------------------------------------
# Comparison with simulations (with reticulations, where the formula of DDD does not apply)
# ---------------------------------------------------------------------------
test_that("P(both crown lineages survive) and P(survive and N = M) agree with simulations", {
  skip_on_cran()
  pars <- c(0.5, 1, 0.4, 0.3, 0.6, 0.4, 8); age <- 3
  sim <- surv_sim(pars, age, 2, 30000, 1)
  se <- function(p) sqrt(p * (1 - p) / sim$nsim)
  p1 <- exp(bdr_cond_logprob(pars, age, 2, S = 3, missnumspec = 0, nmax = 12, cond = 1))
  expect_lt(abs(sim$p - p1), 4 * se(sim$p))
  for (M in 2:4) {
    pM <- exp(bdr_cond_logprob(pars, age, 2, S = M, missnumspec = 0, nmax = 12, cond = 2))
    expect_lt(abs(mean(sim$cnt == M) * length(sim$cnt) / sim$nsim - pM), 4 * se(pM))
  }
})

test_that("a hybrid descends from both crown lineages (hybridization-heavy regime)", {
  skip_on_cran()
  # with the rule that a hybrid is a descendant of both parents the probability is 0.134; if a hybrid
  # of a species with and one without ancestry in lineage A had no ancestry in A it would be 0.031
  pars <- c(0.4, 2, 0.6, 0.1, 2.5, 1, 8); age <- 3
  sim <- surv_sim(pars, age, 2, 30000, 2)
  p1 <- exp(bdr_cond_logprob(pars, age, 2, S = 3, missnumspec = 0, nmax = 12, cond = 1))
  expect_lt(abs(sim$p - p1), 4 * sqrt(sim$p * (1 - sim$p) / sim$nsim))
  expect_gt(p1, 0.1)
})

test_that("P(survival) of a stem agrees with simulations", {
  skip_on_cran()
  pars <- c(0.5, 1, 0.4, 0.3, 0.6, 0.4, 8); age <- 3
  sim <- surv_sim(pars, age, 1, 30000, 4)
  p1 <- exp(bdr_cond_logprob(pars, age, 1, S = 3, missnumspec = 0, nmax = 12, cond = 1))
  expect_lt(abs(sim$p - p1), 4 * sqrt(sim$p * (1 - sim$p) / sim$nsim))
  p2 <- exp(bdr_cond_logprob(pars, age, 1, S = 2, missnumspec = 0, nmax = 12, cond = 2))
  expect_lt(abs(mean(sim$cnt == 2) * length(sim$cnt) / sim$nsim - p2), 4 * sqrt(p2 * (1 - p2) / sim$nsim))
})

test_that("the conditioned likelihood agrees with conditioned simulations (end to end)", {
  skip_on_cran()
  # bdr_sim conditions on survival by rejection.  Among its outputs the frequency of the two-tip network is
  # exp(loglik) with cond = 1; among those with exactly two extant species it is exp(loglik) with cond = 2.
  pars <- c(0.5, 1, 0.4, 0.3, 0.6, 0.4, 8); age <- 2; nsim <- 12000
  set.seed(5)
  n_star <- 0; n2 <- 0; n2_star <- 0
  for (i in 1:nsim) {
    s <- bdr_sim(pars, age); st <- is_star(s$tes); n_star <- n_star + st
    if (sum(s$tes$nodes$type == "tip") == 2) { n2 <- n2 + 1; n2_star <- n2_star + st }
  }
  p1 <- n_star / nsim
  l1 <- exp(bdr_loglik(pars, c(nmax = 12, cond = 1, verbose = 0), star_net(age)))
  expect_lt(abs(p1 - l1), 4 * sqrt(p1 * (1 - p1) / nsim))
  p2 <- n2_star / n2
  l2 <- exp(bdr_loglik(pars, c(nmax = 12, cond = 2, verbose = 0), star_net(age)))
  expect_lt(abs(p2 - l2), 4 * sqrt(p2 * (1 - p2) / n2))
})
