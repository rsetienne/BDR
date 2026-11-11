# BDR 1.0.9: the posterior draws of BDR_NN are restricted to the region that the prior can reach (a lognormal-prior model), and never give Inf or 0.
# A "junk" member is a member of the ensemble whose components have a standard deviation of 1000 (standardized units) in every parameter: this is what the 2-million check found for
# networks far outside the training networks (one member gave components with a standard deviation of thousands, so that exp(z) overflowed).

make_net3 <- function(seed, dd = "species", pars = c(10, 30, 1, 3, 0.05, 0.05, 40)) {
  set.seed(seed)
  for (i in 1:50) { s <- BDR_sim_tes(pars, age = 1.7, soc = 2, dd_type = dd, maxtries = 1000); if (s$status == "ok" && s$n_extant >= 8) return(s$tes) }
  stop("no network")
}
shape_members <- function(model, members, mu_std, sd_std) {             # set the output of the given members: every component is a normal with mean mu_std and sd sd_std (standardized units, no correlation)
  for (k in members) {
    m <- model$members[[k]]; nl <- length(m$layers); M <- m$M; D <- m$D; W <- m$layers[[nl]]$W; b <- m$layers[[nl]]$b
    mur <- M + seq_len(M * D); dgr <- M + M * D + seq_len(M * D); offr <- M + 2 * M * D + seq_len(M * D * (D - 1) / 2)
    W[c(mur, dgr, offr), ] <- 0; b[mur] <- rep(mu_std, M); b[dgr] <- rep(log(expm1(1 / sd_std - 1e-3)), M); b[offr] <- 0          # dg = softplus(b) + 1e-3 = 1 / sd
    m$layers[[nl]]$W <- W; m$layers[[nl]]$b <- b; model$members[[k]] <- m
  }
  model
}
old_draws <- function(model, F, S, n, seed) {                       # the draws of BDR 1.0.8: no restriction, exp(z)
  Xs <- sweep(sweep(matrix(F, ncol = 69), 2, model$x_mean), 2, model$x_sd, "/"); fw <- lapply(model$members, function(m) BDR_nn_forward(m, Xs))
  set.seed(seed); zs <- BDR_nn_sample_i(fw, 1, n, D = 7); exp(sweep(sweep(zs, 2, model$z_sd, "*"), 2, model$z_mean, "+"))
}

ref <- t(vapply(1:40, function(i) BDR_nn_features(make_net3(100 + i)), numeric(69)))
pr <- BDR_nn_lognormal_prior()
base <- BDR_nn_build_model(test_path("nn_toy"), "species", ref, info = list(note = "toy"), prior = pr)
base$z_mean <- pr$meanlog; base$z_sd <- rep(3, 7)                        # z is centred on the prior centre; one standardized unit is 3 ln-units
mu_good <- rep(0, 7); mu_good[7] <- (log(400) - pr$meanlog[7]) / 3; sd_good <- 0.5 * pr$sdlog / 3; sd_good[7] <- 0.1         # K: centred on 400, ln-sd 0.3 (far above S - 1)
good <- shape_members(base, seq_along(base$members), mu_good, sd_good)         # every member: ln-sd = half a prior standard deviation, centred on the prior: all draws inside the region
junk1 <- shape_members(good, 2L, rep(0, 7), rep(500, 7)); junk_all <- shape_members(good, seq_along(good$members), rep(0, 7), rep(500, 7))      # sd = 500 standardized = 1500 ln-units
good_old <- BDR_nn_build_model(test_path("nn_toy"), "species", ref, info = list(note = "toy"))                    # the old (log-uniform) prior
junk_old <- shape_members(good_old, 2L, rep(0, 7), rep(500, 7))
net <- make_net3(7); f <- BDR_nn_features(net); S <- sum(net$nodes$type == "tip")
box_lo <- pr$meanlog - BDR_nn_prior_box_sd * pr$sdlog; box_hi <- pr$meanlog + BDR_nn_prior_box_sd * pr$sdlog
in_box <- function(th) all(sweep(log(th), 2, box_lo, ">=") & sweep(log(th), 2, box_hi, "<="))

test_that("from_z never gives Inf or 0 for a lognormal prior, and the old transform is unchanged", {
  z <- matrix(c(1000, -1000, 800, -800, 0, 5, -5), 1); th <- BDR_nn_from_z(z, 30, pr)
  expect_true(all(is.finite(th)) && all(th > 0)); expect_equal(unname(th[1, 5]), 1)
  expect_equal(unname(BDR_nn_from_z(matrix(c(0, 1, -1, 2, -2, 3, -3), 1), 30, pr)[1, ]), exp(c(0, 1, -1, 2, -2, 3, -3)))              # ordinary values: exactly exp(z)
  z0 <- BDR_nn_to_z(rbind(c(1, 10, 0.5, 2, 0.1, 0.01, 50)), 30); expect_equal(unname(BDR_nn_from_z(z0, 30)), unname(rbind(c(1, 10, 0.5, 2, 0.1, 0.01, 50))), tolerance = 1e-5)
})

test_that("a model without a bad member: nothing changes (same draws as in 1.0.8 for the same random numbers), share_outside is 0", {
  set.seed(11); th <- BDR_nn_posterior(good, matrix(f, 1), S, 400)[[1]]
  expect_identical(attr(th, "share_outside"), 0); expect_equal(dim(th), c(400, 7)); expect_true(in_box(th))
  expect_identical(as.numeric(th), as.numeric(old_draws(good, f, S, 400, 11)))                       # exactly the same numbers
  set.seed(11); th0 <- BDR_nn_posterior(good_old, matrix(f, 1), S, 400)[[1]]                    # old prior: not restricted, not changed
  expect_identical(attr(th0, "share_outside"), 0); expect_equal(dim(th0), c(400, 7))
  r <- BDR_NN(net, "species", model = good, n_draws = 400, seed = 3); expect_identical(r$share_outside, 0); expect_false(any(grepl("outside the region", r$warnings)))
})

test_that("a junk member: the draws are finite and inside the region of the prior; about its share of the draws is reported; BDR_NN warns", {
  old <- old_draws(junk1, f, S, 1000, 5); expect_true(any(!is.finite(old) | old == 0))                    # 1.0.8: Inf and 0 in the draws (exp(+-1500))
  set.seed(5); th <- BDR_nn_posterior(junk1, matrix(f, 1), S, 1000)[[1]]
  expect_equal(dim(th), c(1000, 7)); expect_true(all(is.finite(th)) && all(th > 0)); expect_true(in_box(th))
  so <- attr(th, "share_outside"); expect_gt(so, 0.4); expect_lt(so, 0.6)                        # the junk member has half of the draws and (almost) all of them are outside
  r <- BDR_NN(net, "species", model = junk1, n_draws = 1000, seed = 5)
  expect_true(all(is.finite(as.matrix(r$summary[, c("median", "mean", "lower", "upper")]))) && all(r$summary$lower > 0)); expect_gt(r$share_outside, 0.4)
  expect_true(any(grepl("outside the region that the prior can reach", r$warnings))); expect_output(print(r), "outside the region")
  r2 <- BDR_NN(net, "species", model = junk1, n_draws = 1000, seed = 5, check = FALSE); expect_false(any(grepl("outside the region", r2$warnings))); expect_true(all(is.finite(r2$draws)))
  # the good member alone and the ensemble with the junk member agree where the junk draws are removed: the median is close
  rg <- BDR_NN(net, "species", model = good, n_draws = 4000, seed = 5); rj <- BDR_NN(net, "species", model = junk1, n_draws = 4000, seed = 5)
  expect_lt(max(abs(log(rj$summary$median / rg$summary$median))[1:7]), 0.3)
})

test_that("when every draw is outside, n finite draws are still returned (moved onto the edge of the region) and the share is about 1", {
  set.seed(2); th <- BDR_nn_posterior(junk_all, matrix(f, 1), S, 200)[[1]]
  expect_equal(dim(th), c(200, 7)); expect_true(all(is.finite(th)) && all(th > 0)); expect_true(in_box(th)); expect_gt(attr(th, "share_outside"), 0.95)
  r <- BDR_NN(net, "species", model = junk_all, n_draws = 200, seed = 2); expect_true(any(grepl("outside the region", r$warnings))); expect_true(all(is.finite(r$draws)))
})

test_that("the old (log-uniform prior) model with a junk member is not restricted and has no Inf", {
  set.seed(4); th <- BDR_nn_posterior(junk_old, matrix(f, 1), S, 300)[[1]]
  expect_identical(attr(th, "share_outside"), 0); expect_true(all(is.finite(th)) && all(th > 0))
})

test_that("K is never below S - 1: draws just below the edge are mirrored in it, draws far below are replaced, and neither is counted in share_outside", {
  mu_k <- mu_good; mu_k[7] <- (log(S - 1) - pr$meanlog[7]) / 3                        # K centred exactly on S - 1 (ln-sd 0.3): about half of the draws of the ensemble are below it
  kb <- shape_members(base, seq_along(base$members), mu_k, sd_good)
  old <- old_draws(kb, f, S, 2000, 9); expect_gt(mean(old[, 7] < S - 1), 0.35); expect_lt(mean(old[, 7] < S - 1), 0.65)          # 1.0.8: about half below
  set.seed(9); th <- BDR_nn_posterior(kb, matrix(f, 1), S, 2000)[[1]]
  expect_equal(dim(th), c(2000, 7)); expect_gte(min(th[, 7]), S - 1); expect_true(in_box(th)); expect_identical(attr(th, "share_outside"), 0)
  expect_gt(median(th[, 7]), 1.1 * (S - 1)); expect_lt(median(th[, 7]), 1.4 * (S - 1))                  # all of them folded above the edge: a half-normal of ln-sd 0.3 (median 1.22 x (S - 1))
  # the draws that were above the edge are exactly the draws of 1.0.8; the draws less than 1 ln unit below the edge are mirrored: ln K -> 2 ln(S - 1) - ln K
  above <- old[, 7] >= S - 1; near <- old[, 7] < S - 1 & old[, 7] >= (S - 1) / exp(BDR_nn_K_mirror_width); mirrored <- (S - 1)^2 / old[near, 7]
  expect_gt(sum(near), 800); expect_identical(sum(above) + sum(near) + sum(old[, 7] < (S - 1) / exp(1)), 2000L)
  expect_true(all(vapply(old[above, 7][1:200], function(v) any(th[, 7] == v), TRUE)))
  expect_true(all(vapply(mirrored[1:200], function(v) any(abs(th[, 7] - v) < 1e-9 * v), TRUE)))
  expect_equal(as.numeric(th[1:5, 1:6]), as.numeric(old[1:5, 1:6]))                                  # the other parameters are the draws of 1.0.8
  r <- BDR_NN(net, "species", model = kb, n_draws = 1000, seed = 9); expect_gte(min(r$draws[, "K"]), S - 1); expect_false(any(grepl("outside the region", r$warnings)))
  # K far below the edge (3 ln units, nothing within 1 unit): all first-round draws are replaced; with no acceptable draw in 10 rounds the draws are moved onto the edge
  mu_far <- mu_good; mu_far[7] <- (log(S - 1) - 3 - pr$meanlog[7]) / 3; kf <- shape_members(base, seq_along(base$members), mu_far, sd_good)
  set.seed(9); tf <- BDR_nn_posterior(kf, matrix(f, 1), S, 300)[[1]]; expect_equal(dim(tf), c(300, 7)); expect_true(all(is.finite(tf)) && all(tf[, 7] >= (S - 1) * (1 - 1e-12)));          # (exp(log(S - 1)) can be one rounding step below S - 1)
  expect_identical(attr(tf, "share_outside"), 0)
  # the other parameters are not touched by the limit on K, and K far above S - 1 is not touched either
  set.seed(9); thg <- BDR_nn_posterior(good, matrix(f, 1), S, 500)[[1]]; expect_equal(as.numeric(thg), as.numeric(old_draws(good, f, S, 500, 9)))
  # the old (log-uniform) prior has K >= max(10, S - 1) in its prior already: not changed
  set.seed(9); th0 <- BDR_nn_posterior(good_old, matrix(f, 1), S, 300)[[1]]; expect_identical(attr(th0, "share_outside"), 0)
  # without a number of tips (NA) there is no limit
  fw <- lapply(kb$members, function(m) BDR_nn_forward(m, sweep(sweep(matrix(f, 1), 2, kb$x_mean), 2, kb$x_sd, "/"))); set.seed(9); z <- BDR_nn_draw_z(kb, fw, 1, 500, S = NA)
  expect_lt(min(exp(z[, 7])), S - 1)
})
