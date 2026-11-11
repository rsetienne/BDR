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
  expect_equal(nrow(r$ml$fit), 1L)
  expect_equal(r$ml$fit$conv, 0)
  # the log-likelihood at the true parameters, for the smallest nmax of the table (fast), is the stored one
  row <- r$nmax_table[which.min(r$nmax_table$nmax), ]
  ll <- BDR_loglik(r$example$pars, c(row$nmax, 0, 0), net, dd_type = "species")
  expect_equal(ll, row$loglik, tolerance = 1e-6)
})
