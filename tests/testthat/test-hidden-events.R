# Hidden events: the likelihood of the simplest network (a crown with two tips and
# nothing else) is the probability of that outcome.  It is compared with its frequency
# among UNCONDITIONED simulations (extinct outcomes count as failures).  All hidden
# events contribute: speciation, extinction, subdivision, subpopulation extinction,
# hybridization with unobserved hybrids, and introgression.
#
# The regime in the second test is chosen to discriminate: if the hidden-hybridization
# terms used the factors 2 or 3 of the first draft of main.tex instead of 1, the
# likelihood would be 0.0165 or 0.0196 instead of 0.0132 (simulation: 0.0129 +/- 0.0004).

check_star <- function(pars, age, nsim, seed, nmax = 12) {
  sim <- class_freq_sim(is_star, pars, age, nsim, seed)
  lik <- exp(bdr_loglik(pars, bdr_test_pars2(nmax), star_net(age)))
  expect_lt(abs(sim$p - lik), 4 * sim$se)
  invisible(c(sim = sim$p, lik = lik))
}

test_that("hidden events without reticulations (types are invisible)", {
  skip_on_cran()
  check_star(c(0.3, 2, 0.5, 0.05, 0, 0, 8), age = 2, nsim = 20000, seed = 41)
})

test_that("hidden hybridizations of observed lineages have coefficient 1", {
  skip_on_cran()
  pars <- c(0.8, 3, 0.6, 0.05, 2.5, 0, 10)
  res <- check_star(pars, age = 2, nsim = 40000, seed = 51)
  expect_lt(abs(res[["lik"]] - 0.0132), 5e-4)           # value of the likelihood
  expect_gt(0.0165 - res[["lik"]], 0.002)                # the alternatives are far away
  expect_gt(0.0196 - res[["lik"]], 0.005)
})

# Hidden introgressions (pairs of 1-species; no species is created).  Two terms:
#   an observed 1-lineage with an unobserved 1-species   (coefficient 1)
#   two unobserved 1-species                              (coefficient 1)
# Regime 1 is sensitive to the first: with a coefficient 2 or 0 the likelihood would be 0.0278 or 0.0046
# (simulation: 0.0101 +/- 0.0005; likelihood 0.0111).
# Regime 2 is sensitive to the second: with a coefficient 0 or 2 the likelihood would be 0.0031 or 0.0053
# (simulation: 0.0041 +/- 0.0002; likelihood 0.0040).
test_that("hidden introgression of an observed lineage with an unobserved species has coefficient 1", {
  skip_on_cran()
  res <- check_star(c(0.8, 3, 0.6, 0.05, 0, 2.5, 10), age = 2, nsim = 40000, seed = 5)
  expect_lt(abs(res[["lik"]] - 0.0111), 5e-4)
  expect_lt(res[["lik"]], 0.015); expect_gt(res[["lik"]], 0.007)     # far from 0.0278 and 0.0046
})

test_that("hidden introgression of two unobserved species has coefficient 1", {
  skip_on_cran()
  res <- check_star(c(1, 4, 0.8, 0.02, 0, 4, 10), age = 2, nsim = 60000, seed = 7)
  expect_lt(abs(res[["lik"]] - 0.0040), 3e-4)
  expect_gt(res[["lik"]] - 0.0031, 0.0005)                           # coefficient 0 would give 0.0031
  expect_gt(0.0053 - res[["lik"]], 0.0008)                           # coefficient 2 would give 0.0053
})

test_that("hidden events with all rates switched on", {
  skip_on_cran()
  check_star(c(0.5, 1, 0.4, 0.3, 0.6, 0.4, 8), age = 2, nsim = 20000, seed = 61)
})
