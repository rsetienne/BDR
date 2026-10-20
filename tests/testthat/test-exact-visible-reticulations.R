# Visible hybridization and introgression compared with exact densities.
# In the regime lambda = mu = 0 (K = Inf) the density of a small network follows
# from the generative rules as a small continuous-time Markov chain with killing,
# derived independently of the master equation used in bdr_loglik.

test_that("visible hybridization matches the exact density", {
  a <- 0.4; b <- 0.3; age <- 5
  tA <- 3.5; tB <- 2.8; th <- 1.2            # ages of the two subdivisions and of the hybridization
  net <- make_test_net(c(age, tA, tB, th, 0, 0, 0),
                       c("root", "subdivision", "subdivision", "reticulation", "tip", "tip", "tip"),
                       rbind(c(1, 2), c(1, 3), c(2, 5), c(2, 4), c(3, 6), c(3, 4), c(4, 7)), age)
  t1 <- age - tA; t2 <- age - tB; thf <- age - th
  # after the hybridization: 3 species, j = number of 1-species, killed by further hybridization
  G <- matrix(0, 4, 4)
  for (j in 0:3) {
    if (j < 3) G[j + 1, j + 2] <- a * (3 - j)
    G[j + 1, j + 1] <- -(if (j < 3) a * (3 - j) else 0) - b * choose(j, 2)
  }
  surv <- sum(expm_dense(G, th)[1, ])
  f <- exp(-2 * a * t1) * a * exp(-a * (t2 - t1)) * a * exp(-b * (thf - t2)) * b * surv
  expect_equal(bdr_loglik(c(0, a, 0, 0, b, 0, Inf), bdr_test_pars2(4), net), log(f), tolerance = 1e-9)
})

# Exact density of an introgression between the subpopulations of the two crown species A and B.
# The visible subdivisions of A (age t1) and B (age t2 < t1) and the introgression (age tr < t2) are
# the events of the network; lambda = mu = 0, K = Inf, no hybridization.
exact_introgression <- function(a, mus, cc, age = 5, t1 = 4, t2 = 3, tr = 2) {
  f1 <- age - t1; f2 <- age - t2; fr <- age - tr
  # states (A,B) = (0,0),(0,1),(1,0),(1,1) of free lineages; subdivision a, subpopulation extinction mus;
  # an introgression of two 1-species is visible, hence a kill (rate cc) except the observed one
  G <- matrix(0, 4, 4)
  for (e in list(c(1, 2, a), c(1, 3, a), c(2, 1, mus), c(2, 4, a), c(3, 1, mus), c(3, 4, a),
                 c(4, 2, mus), c(4, 3, mus))) G[e[1], e[2]] <- e[3]
  Gk <- G; diag(Gk) <- -rowSums(G) - c(0, 0, 0, cc)
  v <- c(1, 0, 0, 0) %*% expm_dense(Gk, f1)          # A may subdivide and lose its subpopulation again
  w <- a * c(v[1], v[2])                              # visible subdivision of A (a 0-species): A keeps its subpopulation
  # A is forced (loses nothing: a loss of its subpopulation is a kill); B is free, B = 0 or 1
  G2 <- rbind(c(-a - mus, a), c(mus, -mus - mus - cc))
  w <- w %*% expm_dense(G2, f2 - f1)
  z <- a * w[1] * exp(-(2 * mus + cc) * (fr - f2))    # visible subdivision of B (a 0-species); then both forced
  z <- cc * z                                         # the introgression: both become 0-species
  sum(c(z, 0, 0, 0) %*% expm_dense(Gk, age - fr))
}

test_that("visible introgression (no direction, no new species) matches the exact density", {
  for (cfg in list(c(0.4, 0, 0.5), c(0.4, 0.2, 0.5), c(0.4, 0.2, 0.05), c(0.1, 0.2, 0.9))) {
    net <- intro_pair_net(5, 4, 3, 2)
    ll <- bdr_loglik(c(0, cfg[1], 0, cfg[2], 0, cfg[3], Inf), bdr_test_pars2(4), net)
    expect_equal(ll, log(exact_introgression(cfg[1], cfg[2], cfg[3])), tolerance = 1e-9)
  }
  # other node ages
  net <- intro_pair_net(6, 5, 3.5, 1.2)
  expect_equal(bdr_loglik(c(0, 0.3, 0, 0.1, 0, 0.7, Inf), bdr_test_pars2(4), net),
               log(exact_introgression(0.3, 0.1, 0.7, age = 6, t1 = 5, t2 = 3.5, tr = 1.2)), tolerance = 1e-9)
})

test_that("a network with a reticulation has zero likelihood when the reticulation rates are zero", {
  hyb <- make_test_net(c(5, 3.5, 2.8, 1.2, 0, 0, 0),
                       c("root", "subdivision", "subdivision", "hybridization", "tip", "tip", "tip"),
                       rbind(c(1, 2), c(1, 3), c(2, 5), c(2, 4), c(3, 6), c(3, 4), c(4, 7)), 5)
  intro <- intro_pair_net(5, 4, 3, 2)
  expect_equal(bdr_loglik(c(0, 0.4, 0, 0.2, 0, 0.3, Inf), bdr_test_pars2(4), hyb), -Inf)    # eta_h = 0
  expect_equal(bdr_loglik(c(0, 0.4, 0, 0.2, 0.3, 0, Inf), bdr_test_pars2(4), intro), -Inf)  # eta_i = 0
  expect_equal(bdr_loglik(c(0, 0, 0, 0.2, 0.3, 0.3, Inf), bdr_test_pars2(4), intro), -Inf)  # no subdivision
})

test_that("an introgression needs two visible parents: a parent that is not a subdivision is impossible", {
  # the second parent of the introgression node is the root itself (no subdivision node on that lineage)
  net <- make_test_net(c(5, 4, 2, 0), c("root", "subdivision", "introgression", "tip"),
                       rbind(c(1, 2), c(1, 3), c(2, 4), c(2, 3)), 5)
  expect_equal(bdr_loglik(c(0, 0.4, 0, 0.2, 0.3, 0.5, Inf), bdr_test_pars2(4), net), -Inf)
})
