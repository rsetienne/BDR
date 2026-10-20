# Statistical checks of the simulator against exact results.
# (Seeds are fixed, so the tests are deterministic; they take some seconds.)

test_that("birth-death limit: mean number of species equals the exact value", {
  skip_on_cran()
  set.seed(42)
  la <- 0.5; mu <- 0.2; age <- 4; r <- la - mu
  psurv <- r / (la - mu * exp(-r * age))                       # survival probability of one crown lineage
  expN <- 2 * exp(r * age) / psurv                             # mean size given both crown lineages survive
  ns <- replicate(2000, sum(bdr_sim(c(la, 0, mu, 0, 0, 0, Inf), age)$L$death_age == -1))
  expect_lt(abs(mean(ns) - expN), 4 * sd(ns) / sqrt(length(ns)))
})

absorb_prob <- function(Q, t) {
  f <- function(tt, p, par) list(as.vector(p %*% Q))
  deSolve::ode(c(1, rep(0, nrow(Q) - 1)), c(0, t), f, NULL, rtol = 1e-10, atol = 1e-12)[2, nrow(Q) + 1]
}

test_that("probability of a first hybridization equals the exact value", {
  skip_on_cran()
  set.seed(42)
  a <- 0.4; b <- 0.3; age <- 5; n <- 2000
  # states: no / one / two 1-species among the two crown species, absorbing: hybridization
  Q <- matrix(0, 4, 4); Q[1, 2] <- 2 * a; Q[2, 3] <- a; Q[3, 4] <- b; diag(Q) <- -rowSums(Q)
  sims <- replicate(n, any(bdr_sim(c(0, a, 0, 0, b, 0, Inf), age)$events$event == "hybridization"))
  p <- absorb_prob(Q, age)
  expect_lt(abs(mean(sims) - p), 4 * sqrt(p * (1 - p) / n))
})

test_that("probability of a first introgression (a pair of 1-species) equals the exact value", {
  skip_on_cran()
  set.seed(42)
  a <- 0.4; cc <- 0.25; age <- 5; n <- 2000
  # introgression rate = eta_i per PAIR of 1-species; the two crown species form one pair
  Q <- matrix(0, 4, 4); Q[1, 2] <- 2 * a; Q[2, 3] <- a; Q[3, 4] <- cc; diag(Q) <- -rowSums(Q)
  sims <- replicate(n, any(bdr_sim(c(0, a, 0, 0, 0, cc, Inf), age)$events$event == "introgression"))
  p <- absorb_prob(Q, age)
  expect_lt(abs(mean(sims) - p), 4 * sqrt(p * (1 - p) / n))
})
