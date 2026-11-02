# The two types of diversity dependence (dd_type, new in version 1.0.2; the hybridization rule changed in 1.0.3)
#   "population"  N = number of subpopulations; only the subdivision depends on N   (the model of 1.0.0 and 1.0.1)
#   "species"     N = number of species;        the events that increase the number of species depend on N: the completion and
#                                              the hybridization of two 1-species (the other two hybridizations and all else are constant)
# The references of these tests are independent of the master equation of the likelihood: the chains of the numbers of
# species, and the Gillespie simulator.

# ---- the rates ---------------------------------------------------------------------------------------------------------

test_that("the rates of the two types of diversity dependence", {
  p <- c(0.5, 1.5, 0.1, 0.2, 0.3, 0.4, 20, 0.11, 0.12, 0.13, 0.14)
  N <- c(0, 10, 20, 30)
  rp <- bdr_rates_vec(p, N)                                       # the default is "population"
  expect_equal(rp, bdr_rates_vec(p, N, "population"))
  rs <- bdr_rates_vec(p, N, "species")
  f <- c(1, 0.5, 0, 0)                                              # max(0, 1 - N / K)
  expect_equal(rs$ls, 1.5)                                          # the subdivision does not depend on N
  expect_equal(rs$lam, 0.5 * f)                                      # the completion does
  expect_equal(c(rs$mu, rs$mus), c(0.1, 0.2))                       # extinction and loss do not
  expect_equal(rs$eh11, 0.3 * f)                                    # the hybridization of two 1-species increases the number of species: it depends on N
  expect_equal(rs$eh01, 0.11); expect_equal(rs$eh00, 0.12)   # the 0 x 1 (number stays) and 0 x 0 (decreases) do not, also above K
  expect_equal(c(rs$ei11, rs$ei01, rs$ei00), c(0.4, 0.13, 0.14))   # the introgressions do not
  expect_equal(bdr_dd_count("population", 3, 2), 7)
  expect_equal(bdr_dd_count("species", 3, 2), 5)
})

test_that("dd_type is checked", {
  pars <- c(0.8, 1, 0.2, 0.3, 0.2, 0.1, 8)
  expect_error(bdr_loglik(pars, bdr_test_pars2(4), crown_net(1), dd_type = "subpopulation"))
  expect_error(bdr_loglik_net(pars, bdr_test_pars2(4), crown_net(1), dd_type = "x"), "dd_type")
  expect_error(bdr_sim(pars, age = 1, dd_type = "x"))
  expect_error(bdr_check_dd_type(c("population", "species")), "dd_type")
  expect_equal(bdr_check_dd_type("species"), "species")
})

# ---- no diversity dependence: the two types are the same model ---------------------------------------------------------

test_that("without diversity dependence (K very large) the two types give the same simulations and likelihoods", {
  # (all rates differ: with exact ties between rates, such as eta_h = eta_i, the order in which sample.int() sorts the events
  # changes with a difference of 1e-9 between the rates, and the same random numbers then choose another event)
  pars <- c(1.0, 1.5, 0.3, 0.4, 0.31, 0.22, 1e12, 0.43, 0.37, 0.19, 0.27)
  set.seed(5); a <- bdr_sim(pars, age = 2, dd_type = "population")
  set.seed(5); b <- bdr_sim(pars, age = 2, dd_type = "species")
  expect_identical(a$newick_tes, b$newick_tes)
  expect_equal(a$events, b$events, tolerance = 1e-8)             # the same events (the times differ by about 1e-13)
  expect_equal(b$dd_type, "species")
  for (net in list(hyb3_net(1.5, 1.0, 0.6), intro_net(1.5, 0.7), a$tes)) {
    for (cond in 0:1) {
      p2 <- bdr_test_pars2(8, cond)
      expect_equal(suppressWarnings(bdr_loglik(pars, p2, net, dd_type = "species")),
                   suppressWarnings(bdr_loglik(pars, p2, net, dd_type = "population")), tolerance = 1e-9)
    }
  }
})

test_that("the default dd_type is the population model of version 1.0.1", {
  net <- hyb3_net(1.5, 1.0, 0.6); pars <- pars_neq
  expect_equal(bdr_loglik(pars, bdr_test_pars2(8), net), bdr_loglik(pars, bdr_test_pars2(8), net, dd_type = "population"))
  # with diversity dependence the two types differ
  expect_gt(abs(bdr_loglik(pars, bdr_test_pars2(8), net, dd_type = "species") - bdr_loglik(pars, bdr_test_pars2(8), net)), 1e-3)
})

# ---- trees: independent chains of the numbers of species ---------------------------------------------------------------

test_that("species model: the likelihood of a stem with one tip is the probability that one species is left", {
  for (pars in list(c(0.7, 1.0, 0.2, 0.3, 0, 0, 4), c(0.5, 0.8, 0.3, 0.2, 0, 0, 3), c(0.9, 2, 0, 0.5, 0, 0, 5))) {
    T <- 3
    ch <- chain_species(pars, T, dd_type = "species")
    truth <- log(sum(ch$p[rowSums(ch$st) == 1]))
    expect_equal(bdr_loglik_net(pars, bdr_test_pars2(10), stem_net(T), methode = "analytical", dd_type = "species"), truth, tolerance = 1e-7)
    expect_equal(bdr_loglik_net(pars, bdr_test_pars2(10), stem_net(T), methode = "lsoda", dd_type = "species"), truth, tolerance = 1e-6)
  }
})

test_that("species model: the likelihood of a crown with two tips is the probability that both crown lineages have one species", {
  for (pars in list(c(0.7, 1.0, 0.2, 0.3, 0, 0, 4), c(0.5, 0.8, 0.3, 0.2, 0, 0, 5), c(0.7, 1, 0, 0.3, 0, 0, 6))) {
    T <- 2.5
    ch <- chain_crown(pars, T, dd_type = "species")
    truth <- log(sum(ch$p[ch$st[, 1] + ch$st[, 2] == 1 & ch$st[, 3] + ch$st[, 4] == 1]))
    expect_equal(bdr_loglik_net(pars, bdr_test_pars2(10), crown_net(T), methode = "lsoda", dd_type = "species"), truth, tolerance = 1e-6)
  }
})

test_that("species model: the likelihood of a crown with three tips, integrated over the branching time, is the probability of the outcome", {
  skip_on_cran()
  for (pars in list(c(0.7, 1.0, 0.2, 0.3, 0, 0, 4), c(0.7, 1.5, 0.1, 0.3, 0, 0, 5))) {
    T <- 2.5
    ch <- chain_crown(pars, T, M = 8, dd_type = "species")
    P <- sum(ch$p[ch$st[, 1] + ch$st[, 2] == 2 & ch$st[, 3] + ch$st[, 4] == 1])
    I <- integrate_1(function(t) exp(bdr_loglik_net(pars, bdr_test_pars2(10), tree3_net(T, t), dd_type = "species")), T, n = 20)
    expect_equal(I / P, 1, tolerance = 1e-5)
  }
})

test_that("species model: the likelihood does not depend on the truncation nmax once it is large enough", {
  net <- rand_tree_net(c(3, 2.2, 1.4), seed = 3)
  pars <- c(0.8, 1, 0.2, 0.3, 0, 0, 5)
  expect_equal(bdr_loglik_net(pars, bdr_test_pars2(8), net, dd_type = "species"),
               bdr_loglik_net(pars, bdr_test_pars2(10), net, dd_type = "species"), tolerance = 1e-8)
})

# ---- simulator against the chain of the numbers of species (with hybridization) --------------------------------------------

test_that("species model: the numbers of extant species in simulations are those of the chain of the numbers of 0- and 1-species", {
  skip_on_cran()
  pars <- c(1.2, 1.5, 0.3, 0.4, 0.3, 0.2, 6, 0.5, 0.7, 0.6, 0.2); T <- 1.5; nsim <- 5000
  for (soc in 1:2) {
    set.seed(40 + soc)
    n <- vapply(seq_len(nsim), function(i) { g <- bdr_sim_once(pars, T, soc, "species"); if (is.null(g)) 0L else as.integer(g$n_extant) }, 1L)
    ch <- chain_species(pars, T, start = c(soc, 0), M = 14, dd_type = "species")
    for (k in 0:6) {
      pk <- sum(ch$p[rowSums(ch$st) == k]); phat <- mean(n == k)
      expect_lt(abs(phat - pk) / sqrt(pk * (1 - pk) / nsim), 4)
    }
    expect_lte(max(n), 6L)                                           # the number of species cannot exceed K (= 6)
  }
})

# ---- networks with reticulations: simulations against the likelihood ---------------------------------------------------------

test_that("species model: the likelihood integrated over the times of the nodes is the frequency of the class of networks in simulations", {
  skip_on_cran()
  T <- 1.5; p2 <- bdr_test_pars2(10)
  ll <- function(pars, net) bdr_loglik_net(pars, p2, net, methode = "odeint::runge_kutta_fehlberg78", dd_type = "species")
  for (pars in list(c(1.2, 1.5, 0.3, 0.4, 0.5, 0.4, 5), c(1.2, 1.5, 0.3, 0.4, 0.15, 0.25, 6, 0.5, 0.7, 0.6, 0.2))) {
    c1 <- integrate_1(function(t) exp(ll(pars, intro_net(T, t))), T)               # crown, two tips, one introgression "2,0,1,0"
    c2 <- integrate_1(function(t) exp(ll(pars, hyb_net(T, t))), T)                 # crown, one tip, the crown lineages hybridize "1,1,0,0"
    c4 <- integrate_2(function(t1, t2) exp(ll(pars, sister_net(T, t1, t2))), T)    # stem, one tip, a subdivision, then the hybridization "1,1,0,1"
    keys <- class_keys(pars, T, 2, 10000, 11, "species")
    for (cl in list(list("2,0,1,0", c1), list("1,1,0,0", c2)))
      expect_lt(abs(mean(keys == cl[[1]]) - cl[[2]]) / sqrt(cl[[2]] * (1 - cl[[2]]) / 10000), 4)
    keys1 <- class_keys(pars, T, 1, 6000, 12, "species")
    expect_lt(abs(mean(keys1 == "1,1,0,1") - c4) / sqrt(c4 * (1 - c4) / 6000), 4)
  }
})

test_that("species model: the likelihood ratio of two parameter sets, averaged over networks simulated under the first, is the probability under the second", {
  skip_on_cran()
  # E_theta0 [ L_theta1 / L_theta0 ; network in a class ] = P_theta1 (network in the class): a test of the likelihood of every
  # kind of network at once (the class: at most 5 tips and 3 reticulations, both crown lineages survive).  K is small, so the
  # diversity dependence of the completion and of the hybridization matters, and it differs between the two parameter sets.
  th0 <- c(1.2, 1.5, 0.3, 0.4, 0.15, 0.25, 6, 0.5, 0.7, 0.6, 0.2)
  th1 <- c(1.0, 1.7, 0.35, 0.3, 0.2, 0.2, 7.5, 0.4, 0.8, 0.5, 0.3)
  T <- 1.5; p2 <- bdr_test_pars2(10)
  in_class <- function(net) { cn <- net_counts(net); cn["tips"] <= 5 && cn["hyb"] + cn["intro"] <= 3 }
  set.seed(21); n0 <- 2500; x <- numeric(n0)
  for (i in seq_len(n0)) {
    net <- sim_extant_net(th0, T, 2, "species")
    if (is.null(net) || !in_class(net)) next
    x[i] <- exp(bdr_loglik_net(th1, p2, net, dd_type = "species") - bdr_loglik_net(th0, p2, net, dd_type = "species"))
  }
  set.seed(22); n1 <- 15000; hit <- 0
  for (i in seq_len(n1)) { net <- sim_extant_net(th1, T, 2, "species"); if (!is.null(net) && in_class(net)) hit <- hit + 1 }
  est <- mean(x); se <- sqrt(var(x) / n0 + (hit / n1) * (1 - hit / n1) / n1)
  expect_lt(abs(est - hit / n1) / se, 4)
})

# ---- conditioning ---------------------------------------------------------------------------------------------------------

test_that("species model: the probability of the conditioning event is the fraction of surviving simulations", {
  skip_on_cran()
  pars <- c(1.0, 1.5, 0.4, 0.3, 0.3, 0.2, 5); T <- 2
  for (soc in 1:2) {
    p1 <- exp(bdr_cond_logprob(pars, T, soc, S = 1, missnumspec = 0, nmax = 12, cond = 1, methode = "odeint::runge_kutta_fehlberg78",
                               dd_type = "species"))
    set.seed(50 + soc); nsim <- 6000
    hit <- mean(vapply(seq_len(nsim), function(i) !is.null(sim_extant_net(pars, T, soc, "species")), TRUE))
    expect_lt(abs(hit - p1) / sqrt(p1 * (1 - p1) / nsim), 4)
    # the probabilities of surviving with M species add up to the probability of surviving
    pM <- sum(vapply(1:7, function(M) exp(bdr_cond_logprob(pars, T, soc, S = M, missnumspec = 0, nmax = 12, cond = 2,
                                                          methode = "odeint::runge_kutta_fehlberg78", dd_type = "species")), 1))
    expect_equal(pM, p1, tolerance = 1e-5)
  }
})

test_that("species model: the conditioned likelihood is the unconditioned likelihood divided by the probability of the conditioning event", {
  pars <- c(0.9, 1.2, 0.3, 0.3, 0.2, 0.2, 5); net <- hyb3_net(1.5, 1.0, 0.6)
  l0 <- bdr_loglik(pars, bdr_test_pars2(8, cond = 0), net, dd_type = "species")
  l1 <- bdr_loglik(pars, bdr_test_pars2(8, cond = 1), net, dd_type = "species")
  lp <- bdr_cond_logprob(pars, 1.5, 2, S = 2, missnumspec = 0, nmax = 8, cond = 1, methode = "odeint::runge_kutta_fehlberg78",
                         dd_type = "species")
  expect_equal(l1, l0 - lp, tolerance = 1e-8)
})

# ---- maximum likelihood ---------------------------------------------------------------------------------------------------

test_that("bdr_ML with dd_type = 'species' maximizes the likelihood of the species model", {
  skip_on_cran()
  set.seed(8)
  for (i in 1:200) {
    sim <- bdr_sim(c(0.8, 1.5, 0.2, 0.2, 0, 0, 8), age = 2, dd_type = "species")
    nt <- sum(sim$tes$nodes$type == "tip")
    if (nt >= 4 && nt <= 6) break
  }
  net <- sim$tes
  fixed <- c(1.5, 0.2, 0.2, 0, 0, 12)
  ll0 <- bdr_loglik(c(0.3, fixed), bdr_test_pars2(8), net, dd_type = "species")
  utils::capture.output(res <- bdr_ML(net, initparsopt = 0.3, idparsopt = 1, parsfix = fixed, nmax = 8, dd_type = "species",
                                      tol = c(1e-2, 1e-2, 1e-3), maxiter = 60))
  expect_equal(res$conv, 0)
  expect_gte(res$loglik, ll0 - 1e-8)
  expect_equal(res$loglik, bdr_loglik(c(res$lambda, fixed), bdr_test_pars2(8), net, dd_type = "species"), tolerance = 1e-6)
  expect_error(bdr_ML(net, initparsopt = 0.3, idparsopt = 1, parsfix = fixed, nmax = 8, dd_type = "x"))
})
