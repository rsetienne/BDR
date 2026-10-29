# The likelihood without reticulations against independent calculations that follow the NUMBERS of 0- and 1-species
# (not the lineages): for a stem and for a crown with two tips the likelihood is the probability of the outcome; for a
# tree with a branching time, the likelihood integrated over that time is the probability of the outcome.
# The reticulation rates are zero: with them the species-level chain also counts histories in which a hybrid is seen.

test_that("the likelihood of a stem with one tip is the probability that one species is left", {
  for (pars in list(c(0.7, 1.0, 0, 0.3, 0, 0, 1e6), c(0.7, 1.0, 0.2, 0.3, 0, 0, 6), c(0.5, 0.8, 0.3, 0.2, 0, 0, 4))) {
    T <- 3
    ch <- chain_species(pars, T)
    truth <- log(sum(ch$p[rowSums(ch$st) == 1]))
    expect_equal(bdr_loglik_net(pars, bdr_test_pars2(24), stem_net(T), methode = "analytical"), truth, tolerance = 1e-7)
  }
})

test_that("the likelihood of a crown with two tips is the probability that both crown lineages have one species", {
  for (pars in list(c(0.7, 1.0, 0.2, 0.3, 0, 0, 6), c(0.5, 0.8, 0.3, 0.2, 0, 0, 5), c(0.7, 1, 0, 0.3, 0, 0, 8))) {
    T <- 2.5
    ch <- chain_crown(pars, T)
    truth <- log(sum(ch$p[ch$st[, 1] + ch$st[, 2] == 1 & ch$st[, 3] + ch$st[, 4] == 1]))
    expect_equal(bdr_loglik_net(pars, bdr_test_pars2(22), crown_net(T), methode = "lsoda"), truth, tolerance = 1e-6)
  }
})

test_that("the likelihood of a crown with three tips, integrated over the branching time, is the probability of the outcome", {
  skip_on_cran()
  for (pars in list(c(0.7, 1.0, 0.2, 0.3, 0, 0, 6), c(0.7, 1, 0, 0.3, 0, 0, 8))) {
    T <- 2.5
    ch <- chain_crown(pars, T, M = 8)
    P <- sum(ch$p[ch$st[, 1] + ch$st[, 2] == 2 & ch$st[, 3] + ch$st[, 4] == 1])
    I <- integrate_1(function(t) exp(bdr_loglik_net(pars, bdr_test_pars2(18), tree3_net(T, t), methode = "odeint::runge_kutta_fehlberg78")), T, n = 20)
    expect_equal(I / P, 1, tolerance = 1e-5)
  }
})

test_that("the likelihood does not depend on the truncation nmax once it is large enough", {
  net <- rand_tree_net(c(3, 2.2, 1.4), seed = 3)
  pars <- c(0.8, 1, 0.2, 0.3, 0, 0, 12)
  expect_equal(bdr_loglik_net(pars, bdr_test_pars2(9), net), bdr_loglik_net(pars, bdr_test_pars2(11), net), tolerance = 1e-6)
})
