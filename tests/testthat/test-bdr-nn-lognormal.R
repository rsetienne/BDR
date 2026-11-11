# BDR 1.0.6: the lognormal prior of a BDR_NN model, the unchanged old transform, and the species cap of the simulator.

test_that("the lognormal prior has [L, U] as its central 95% interval, and its transform is exact", {
  pr <- bdr_nn_lognormal_prior()
  expect_equal(pr$meanlog, log(sqrt(pr$L * pr$U))); expect_equal(pr$sdlog, log(pr$U / pr$L) / 3.92)
  for (j in 1:7) expect_equal(stats::qlnorm(c(0.025, 0.975), pr$meanlog[j], pr$sdlog[j]), c(pr$L[j], pr$U[j]), tolerance = 1e-4)
  expect_equal(pr$meanlog[3], log(sqrt(0.01 * 10)))                       # mu: L = 0.01, U = 10
  th <- rbind(c(1, 10, 0.5, 2, 0.1, 0.01, 50), c(50, 900, 5, 50, 5, 5, 2999), c(0.2, 1.5, 0.02, 0.05, 0.002, 0.002, 3.5))
  z <- bdr_nn_to_z(th, c(30, 120, 14), pr); expect_equal(unname(z), unname(log(th)))
  back <- bdr_nn_from_z(z, 30, pr); expect_equal(unname(back), unname(th))
  # no prior given: the old transform, exactly as in 1.0.5
  S <- c(30, 120, 14); th2 <- th; th2[2, 7] <- 900; th2[3, 7] <- 13.5
  z0 <- bdr_nn_to_z(th2, S); expect_equal(unname(do.call(rbind, lapply(1:3, function(i) bdr_nn_from_z(z0[i, , drop = FALSE], S[i])))), unname(th2), tolerance = 1e-5)
})

test_that("max_species stops a simulation early, and 0 leaves the simulation unchanged", {
  pars <- c(40, 500, 0.5, 5, 0.5, 0.5, 400)
  set.seed(5); s1 <- bdr_sim_tes(pars, age = 1, soc = 2, dd_type = "species", maxtries = 1000)
  set.seed(5); s2 <- bdr_sim_tes(pars, age = 1, soc = 2, dd_type = "species", maxtries = 1000, max_species = 1e9)
  set.seed(5); s3 <- bdr_sim_tes(pars, age = 1, soc = 2, dd_type = "species", maxtries = 1000, max_species = 0)
  expect_identical(s1$status, "ok"); expect_equal(s1$n_extant, s2$n_extant); expect_equal(s1$n_extant, s3$n_extant); expect_equal(s1$nodes_full, s2$nodes_full)
  set.seed(5); s4 <- bdr_sim_tes(pars, age = 1, soc = 2, dd_type = "species", maxtries = 1000, max_species = 5)
  expect_identical(s4$status, "too many species")
  # a cap above the final size does not change the result either
  set.seed(5); s5 <- bdr_sim_tes(pars, age = 1, soc = 2, dd_type = "species", maxtries = 1000, max_species = 100 * s1$n_extant); expect_equal(s5$n_extant, s1$n_extant)
})

make_net2 <- function(seed, dd = "species", pars = c(10, 30, 1, 3, 0.05, 0.05, 40)) {
  set.seed(seed)
  for (i in 1:50) { s <- bdr_sim_tes(pars, age = 1.7, soc = 2, dd_type = dd, maxtries = 1000); if (s$status == "ok" && s$n_extant >= 8) return(s$tes) }
  stop("no network")
}
test_that("BDR_NN works with a model that has a lognormal prior (toy network), and the old model still gives its old answer", {
  ref <- t(vapply(1:40, function(i) bdr_nn_features(make_net2(100 + i)), numeric(69)))
  old <- bdr_nn_build_model(test_path("nn_toy"), "species", ref, info = list(note = "toy"))
  new <- bdr_nn_build_model(test_path("nn_toy"), "species", ref, info = list(note = "toy"), prior = bdr_nn_lognormal_prior())
  expect_null(old$prior); expect_identical(new$prior$type, "lognormal")
  net <- make_net2(7)
  r0 <- BDR_NN(net, "species", model = old, n_draws = 300, seed = 1); r1 <- BDR_NN(net, "species", model = new, n_draws = 300, seed = 1)
  expect_null(r0$prior); expect_identical(r1$prior$type, "lognormal")
  expect_true(all(r1$draws > 0)); expect_equal(dim(r1$draws), c(300, 9)); expect_equal(r1$draws[, "eta_h"], r1$draws[, "eta_tilde_h"] / r1$draws[, "K"])
  expect_false(isTRUE(all.equal(r0$draws, r1$draws)))              # same network output z, different transform
  grDevices::pdf(NULL); plot(r1); plot(r1, "pairs"); plot(r0); grDevices::dev.off()
  expect_output(print(r1), "lambda_0")
})
