# The file that the vignette reads (made by inst/extdata/BDR_vignette_precompute.R): it must be there, the networks in it must be valid,
# and the likelihood function must give the value that is stored for the example network.
test_that("the stored results of the vignette are complete and consistent", {
  f <- system.file("extdata", "BDR_vignette_results.rds", package = "BDR")
  skip_if(!nzchar(f), "stored vignette results not installed")
  r <- readRDS(f)
  expect_true(all(c("info", "example", "nmax_table", "ml", "slices", "nn_small", "example_large", "nn_large", "calibration") %in% names(r)))
  net <- BDR_newick2net(r$example$newick)
  expect_silent(BDR_network_check(net))
  expect_equal(sum(net$nodes$type == "tip"), r$example$tips)
  big <- BDR_newick2net(r$example_large$newick)
  expect_silent(BDR_network_check(big))
  expect_equal(sum(big$nodes$type == "tip"), r$example_large$tips)
  expect_s3_class(r$nn_small, "bdr_nn")
  expect_s3_class(r$nn_large, "bdr_nn")
  # since 1.0.31 the neural network results are those of the default model, NSF version 2 (inst/extdata/BDR_vignette_refresh_nn.R)
  expect_identical(c(r$nn_small$model_family, r$nn_large$model_family, r$population$nn$model_family), rep("NSF", 3))
  expect_identical(r$info$nn$model_files, c("BDR_NN_NSF_species_v2.rds", "BDR_NN_NSF_population_v2.rds"))
  expect_equal(length(unique(r$calibration$id)), 60L); expect_true(all(r$calibration$tips >= 8 & r$calibration$tips <= 300))
  expect_equal(nrow(r$ml$fit), 1L)
  expect_equal(r$ml$fit$conv, 0)
  # the log-likelihood at the true parameters, for the smallest nmax of the table (fast), is the stored one
  row <- r$nmax_table[which.min(r$nmax_table$nmax), ]
  ll <- BDR_loglik(r$example$pars, c(row$nmax, 0, 0), net, dd_type = "species")
  expect_equal(ll, row$loglik, tolerance = 1e-6)
})

# The population example (Section 10 of the vignette), added by inst/extdata/BDR_vignette_precompute_population.R.
test_that("the stored population example of the vignette is complete and consistent", {
  f <- system.file("extdata", "BDR_vignette_results.rds", package = "BDR")
  skip_if(!nzchar(f), "stored vignette results not installed")
  r <- readRDS(f)
  expect_true("population" %in% names(r))
  pop <- r$population
  expect_true(all(c("info", "example", "nmax_table", "ml", "slices", "nn") %in% names(pop)))
  net <- BDR_newick2net(pop$example$newick)
  expect_silent(BDR_network_check(net))
  expect_equal(sum(net$nodes$type == "tip"), pop$example$tips)
  expect_s3_class(pop$nn, "bdr_nn")
  expect_equal(pop$nn$dd_type, "population")
  expect_equal(nrow(pop$ml$fit), 1L)
  # the log-likelihood at the true parameters, for the smallest nmax of the table (fast), is the stored one
  row <- pop$nmax_table[which.min(pop$nmax_table$nmax), ]
  ll <- BDR_loglik(pop$example$pars, c(row$nmax, 0, 0), net, dd_type = "population")
  expect_equal(ll, row$loglik, tolerance = 1e-6)
  # the species results are still there and unchanged in kind
  expect_equal(r$example$tips, sum(BDR_newick2net(r$example$newick)$nodes$type == "tip"))
})

# The four-parameter search of the population example did not converge; what is stored is the path and its best point.
test_that("the stored four-parameter search of the population example is consistent", {
  f <- system.file("extdata", "BDR_vignette_results.rds", package = "BDR")
  skip_if(!nzchar(f), "stored vignette results not installed")
  skip_on_cran()
  pop <- readRDS(f)$population
  m <- pop$ml4
  expect_true(all(c("conv", "trace", "pars", "loglik", "check", "loglik_truth") %in% names(m)))
  expect_false(m$conv == 0)                                         # the search was stopped by the limit of iterations
  expect_equal(names(m$trace), c("iteration", "lambda_s0", "eta_h", "eta_i", "K", "loglik"))
  expect_equal(names(m$pars), c("lambda", "lambda_s0", "mu", "mu_s", "eta_h", "eta_i", "K"))
  expect_equal(m$loglik, m$trace$loglik[nrow(m$trace)])
  expect_equal(nrow(m$check), 4L)
  expect_true(all(is.finite(m$check$loglik)))
  net <- BDR_newick2net(pop$example$newick)
  ll <- BDR_loglik(m$pars, c(m$nmax, 0, 0), net, dd_type = "population")
  expect_equal(ll, m$check$loglik[1], tolerance = 1e-6)             # the stored check is what the package computes (the network was written as text, which rounds branch lengths)
  expect_equal(ll, m$loglik, tolerance = 1e-4)                      # and the path printed by BDR_ML has the same value
})
