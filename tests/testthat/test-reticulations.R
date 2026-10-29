# The weights of the reticulation nodes of the likelihood (hybridization, introgression, subdivision)

# ---- exact formulas without subdivisions (lambda_s0 = 0: only 0-species exist) --------------------------------------

test_that("a hybridization of the two crown lineages has the likelihood eta_h00 exp(-(2 mu + eta_h00 + eta_i00)(T - t)) exp(-mu t)", {
  T <- 2; t <- 0.8; mu <- 0.15
  for (pars in list(c(0.5, 0, mu, 0.3, 0.3, 0.2, 10), c(0.5, 0, mu, 0.3, 0.9, 0.1, 10, 0.7, 0.3, 0.2, 0.2))) {
    p <- bdr_pars11(pars); eh <- p[9]; ei <- p[11]
    expect_equal(bdr_loglik(pars, bdr_test_pars2(4), hyb_net(T, t)), log(eh) - (2 * mu + eh + ei) * (T - t) - mu * t, tolerance = 1e-8)
  }
})

test_that("an introgression between the two crown lineages has the likelihood eta_i00 exp(-(2 mu + eta_h00 + eta_i00) T)", {
  T <- 2; t <- 0.8; mu <- 0.15
  for (pars in list(c(0.5, 0, mu, 0.3, 0.3, 0.2, 10), c(0.5, 0, mu, 0.3, 0.9, 0.1, 10, 0.7, 0.3, 0.2, 0.25))) {
    p <- bdr_pars11(pars); eh <- p[9]; ei <- p[11]
    expect_equal(bdr_loglik(pars, bdr_test_pars2(4), intro_net(T, t)), log(ei) - (2 * mu + eh + ei) * T, tolerance = 1e-8)
  }
})

test_that("only the rates of two 0-species matter when there are no 1-species", {
  net <- hyb_net(2, 0.8)
  a <- bdr_loglik(c(0.5, 0, 0.15, 0.3, 0.9, 0.1, 10, 0.7, 0.3, 0.2, 0.25), bdr_test_pars2(4), net)
  b <- bdr_loglik(c(0.5, 0, 0.15, 0.3, 0.1, 0.8, 10, 0.1, 0.3, 0.9, 0.25), bdr_test_pars2(4), net)
  expect_equal(a, b, tolerance = 1e-10)
  expect_equal(bdr_loglik(c(0.5, 0, 0.15, 0.3, 0.9, 0.1, 10, 0.7, 0, 0.2, 0.25), bdr_test_pars2(4), net), -Inf)
})

# ---- rates that are zero make a network impossible ---------------------------------------------------------------

test_that("a network with a reticulation has likelihood zero if the rate of that reticulation is zero", {
  p0 <- c(1.2, 1.5, 0.3, 0.4, 0, 0, 8)
  expect_equal(bdr_loglik(p0, bdr_test_pars2(6), hyb3_net(1.5, 1.0, 0.6)), -Inf)
  expect_equal(bdr_loglik(p0, bdr_test_pars2(6), intro_net(1.5, 0.7)), -Inf)
  expect_true(is.finite(bdr_loglik(replace(p0, 5, 0.3), bdr_test_pars2(6), hyb3_net(1.5, 1.0, 0.6))))
  expect_equal(bdr_loglik(replace(p0, 5, 0.3), bdr_test_pars2(6), intro_net(1.5, 0.7)), -Inf)     # an introgression is not a hybridization
  expect_true(is.finite(bdr_loglik(replace(p0, 6, 0.3), bdr_test_pars2(6), intro_net(1.5, 0.7))))
  expect_equal(bdr_loglik(replace(p0, 6, 0.3), bdr_test_pars2(6), hyb3_net(1.5, 1.0, 0.6)), -Inf)
})

test_that("the two lineages of one subdivision cannot hybridize before the speciation is completed", {
  net <- sister_net(1.5, 1.0, 0.6)
  pars <- c(0, 1.5, 0.3, 0.4, 0.5, 0.4, 8)                  # lambda = 0: a 1-species never completes its speciation
  expect_equal(bdr_loglik(pars, bdr_test_pars2(6), net), -Inf)
  expect_true(is.finite(bdr_loglik(replace(pars, 1, 1.2), bdr_test_pars2(6), net)))
})

# ---- symmetry: the likelihood does not depend on how the nodes of the network are numbered ------------------------------

test_that("the likelihood does not depend on the numbering of the nodes or on the order of the children", {
  T <- 1.5
  a <- hyb3_net(T, 1.0, 0.6)
  # the same network with another numbering: root 1, tip 2 (the child of the subdivision that does not hybridize),
  # hybridization 3, hybrid tip 4, subdivision 5; the edges are listed in another order
  b <- make_test_net(c(T, 0, 0.6, 0, 1.0), c("root", "tip", "hybridization", "tip", "subdivision"),
                     c(5, 3, 1, 5, 1), c(2, 4, 3, 3, 5), T)
  expect_equal(net_counts(a), net_counts(b))
  for (pars in list(pars_eq, pars_neq)) {
    expect_equal(bdr_loglik(pars, bdr_test_pars2(8), a), bdr_loglik(pars, bdr_test_pars2(8), b), tolerance = 1e-10)
  }
  # introgression: the order of the two lineages does not matter
  c1 <- intro_net(T, 0.7)
  c2 <- make_test_net(c(T, 0.7, 0.7, 0.7, 0, 0), c("root", "attachment", "attachment", "introgression", "tip", "tip"),
                      c(1, 1, 3, 2, 3, 2), c(3, 2, 6, 5, 4, 4), T)
  expect_equal(bdr_loglik(pars_neq, bdr_test_pars2(8), c1), bdr_loglik(pars_neq, bdr_test_pars2(8), c2), tolerance = 1e-10)
})

# ---- simulations: class frequencies against integrals of the likelihood ----------------------------------------------

# the classes ("tips,hyb,intro,subd") of the networks of unconditioned simulations ("ext": a crown lineage has no extant descendants)
class_keys <- function(pars, age, soc, nsim, seed) {
  set.seed(seed)
  vapply(seq_len(nsim), function(i) {
    net <- sim_extant_net(pars, age, soc)
    if (is.null(net)) "ext" else paste(net_counts(net), collapse = ",")
  }, "")
}

test_that("the likelihood integrated over the times of the nodes is the frequency of the class of networks in simulations", {
  skip_on_cran()
  T <- 1.5; p2 <- bdr_test_pars2(12)
  ll <- function(pars, net) bdr_loglik_net(pars, p2, net, methode = "odeint::runge_kutta_fehlberg78")
  for (pars in list(pars_eq, pars_neq)) {
    # crown, two tips, one introgression: the class "2,0,1,0"
    c1 <- integrate_1(function(t) exp(ll(pars, intro_net(T, t))), T)
    # crown, one tip, the two crown lineages hybridize: "1,1,0,0"
    c2 <- integrate_1(function(t) exp(ll(pars, hyb_net(T, t))), T)
    # stem, one tip, a subdivision followed by the hybridization of its two lineages: "1,1,0,1"
    c4 <- integrate_2(function(t1, t2) exp(ll(pars, sister_net(T, t1, t2))), T)
    keys <- class_keys(pars, T, 2, 10000, 11)
    for (cl in list(list("2,0,1,0", c1), list("1,1,0,0", c2)))
      expect_lt(abs(mean(keys == cl[[1]]) - cl[[2]]) / sqrt(cl[[2]] * (1 - cl[[2]]) / 10000), 4)
    keys1 <- class_keys(pars, T, 1, 6000, 12)
    expect_lt(abs(mean(keys1 == "1,1,0,1") - c4) / sqrt(c4 * (1 - c4) / 6000), 4)
  }
})

test_that("the likelihood ratio of two parameter sets, averaged over networks simulated under the first, is the probability under the second", {
  skip_on_cran()
  # E_theta0 [ L_theta1 / L_theta0 ; network in a class ] = P_theta1 (network in the class): a test of the likelihood of every
  # kind of network at once (the class: at most 5 tips and 3 reticulations, both crown lineages survive)
  th0 <- pars_neq; th1 <- c(1.0, 1.7, 0.35, 0.3, 0.2, 0.2, 8, 0.4, 0.8, 0.5, 0.3)
  T <- 1.5; p2 <- bdr_test_pars2(12)
  in_class <- function(net) { cn <- net_counts(net); cn["tips"] <= 5 && cn["hyb"] + cn["intro"] <= 3 }
  set.seed(21); n0 <- 2500; x <- numeric(n0)
  for (i in seq_len(n0)) {
    net <- sim_extant_net(th0, T, 2)
    if (is.null(net) || !in_class(net)) next
    x[i] <- exp(bdr_loglik_net(th1, p2, net) - bdr_loglik_net(th0, p2, net))
  }
  set.seed(22); n1 <- 15000; hit <- 0
  for (i in seq_len(n1)) { net <- sim_extant_net(th1, T, 2); if (!is.null(net) && in_class(net)) hit <- hit + 1 }
  est <- mean(x); se <- sqrt(var(x) / n0 + (hit / n1) * (1 - hit / n1) / n1)
  expect_lt(abs(est - hit / n1) / se, 4)
})
