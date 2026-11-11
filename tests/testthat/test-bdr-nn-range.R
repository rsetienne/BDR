# The range check of BDR_NN (bdr_nn_outside_range, since 1.0.7): the 23 summary numbers that are logarithms of counts (tips, lineages through time, 1 + hybridizations,
# 1 + introgressions) are compared as whole numbers.  Before 1.0.7 every network with exactly 8 tips got the warning "outside the range of the training networks",
# because the lower limit of logS in the model file, log(8) read from single-precision training files, is 5.7e-9 above log(8) in double precision.

# a network with at least 8 tips (the same helper as in test-bdr-nn.R; each test file has its own environment)
make_net <- function(seed, dd = "species", pars = c(10, 30, 1, 3, 0.05, 0.05, 40)) {
  set.seed(seed)
  for (i in 1:50) { s <- bdr_sim_tes(pars, age = 1.7, soc = 2, dd_type = dd, maxtries = 1000); if (s$status == "ok" && s$n_extant >= 8) return(s$tes) }
  stop("no network")
}
f32 <- function(x) readBin(writeBin(as.numeric(x), raw(), size = 4), "numeric", n = length(x), size = 4)       # round to single precision, as the limits of a model file
nm <- bdr_nn_feature_names()
count_names <- c(bdr_nn_count_features()$log, bdr_nn_count_features()$log1p)

# a "model reference" in which every number has the same limits [0.5, 0.5]; the limits of the count numbers in `set` are replaced by counts (single precision)
make_ref <- function(set = character(0), lo = numeric(0), hi = numeric(0)) {
  ref <- list(min = rep(0.5, 69), max = rep(0.5, 69))
  for (i in seq_along(set)) { log1p_type <- set[i] %in% c("n_h", "n_i"); tr <- if (log1p_type) log1p else log; j <- match(set[i], nm)
    ref$min[j] <- f32(tr(lo[i])); ref$max[j] <- f32(tr(hi[i])) }
  ref
}
# the 69 numbers of one network: 0.5 everywhere except the count number `name`, which is log (log1p for n_h, n_i) of `count`
feat <- function(name, count) { f <- rep(0.5, 69); names(f) <- nm; f[name] <- if (name %in% c("n_h", "n_i")) log1p(count) else log(count); f }

test_that("the 23 count numbers are the logarithms of whole numbers in bdr_nn_features()", {
  expect_length(count_names, 23); expect_true(all(count_names %in% nm))
  for (seed in 1:6) { net <- make_net(seed, "species", if (seed %% 2) c(10, 30, 1, 3, 0.05, 0.05, 40) else c(30, 200, 1, 5, 0.3, 0.3, 80)); f <- bdr_nn_features(net)
    cnt <- c(exp(f[c("logS", paste0("ltt", 1:20))]), expm1(f[c("n_h", "n_i")])); expect_lt(max(abs(cnt - round(cnt))), 1e-8) }
})

test_that("a network with exactly 8 or 1000 tips is not outside the range, however the limits were rounded in single precision (the false warning of 1.0.6)", {
  ref <- make_ref("logS", 8, 1000)
  expect_gt(ref$min[1], log(8) + 1e-9)                              # the old rule (tolerance 1e-9) flagged 8 tips: the stored limit is above log(8)
  k <- c(7, 8, 9, 999, 1000, 1001)
  F <- t(vapply(k, function(x) feat("logS", x), numeric(69)))
  out <- bdr_nn_outside_range(F, ref)
  expect_identical(out[, 1], c(TRUE, FALSE, FALSE, FALSE, FALSE, TRUE))
  expect_false(any(out[, -1]))                                       # nothing else is flagged
  expect_identical(bdr_nn_outside_range(F[2, ], ref)[1, ], matrix(FALSE, 1, 69)[1, ])    # one network as a vector (as in BDR_NN)
})

test_that("every count number: the smallest and largest count of the training range are inside, one less and one more are outside (single-precision limits)", {
  set.seed(1)
  for (name in count_names) for (trial in 1:60) {
    top <- if (name == "n_i") 240000 else if (name == "n_h") 21000 else 2000        # the largest limits of the models trained so far
    lo <- if (name %in% c("n_h", "n_i")) sample(0:20, 1) else sample(1:12, 1)
    hi <- sample(c(lo + sample(1:50, 1), sample(100:top, 1)), 1)
    ref <- make_ref(name, lo, hi)
    F <- t(vapply(c(lo, hi, lo - 1, hi + 1), function(x) feat(name, max(x, 0)), numeric(69)))     # a count of -1 does not exist: for lo = 0 row 3 repeats lo
    out <- bdr_nn_outside_range(F, ref)[, match(name, nm)]
    row3 <- !(name %in% c("n_h", "n_i") && lo == 0)                  # lo - 1 is outside the range, unless it is -1
    expect_identical(unname(out), c(FALSE, FALSE, row3, TRUE), info = paste(name, "limits", lo, hi))
  }
})

test_that("a count limit too large for single precision is compared like a real number, and the other numbers are compared as before", {
  ref <- make_ref("n_i", 0, 5e6)                                     # the single-precision error of such a limit is above 0.25 of a count: no rounding to whole numbers
  F <- t(vapply(c(1e6, 6e6, 5e7), function(x) feat("n_i", x), numeric(69)))
  expect_identical(unname(bdr_nn_outside_range(F, ref)[, 3]), c(FALSE, TRUE, TRUE))
  # real numbers (here a branch length) with limits [0.2, 0.4]: absolute tolerance 1e-9 as in 1.0.6
  ref <- list(min = rep(0.2, 69), max = rep(0.4, 69)); j <- match("term_q50", nm)
  F <- matrix(0.3, 5, 69); F[, j] <- c(0.2 - 5e-10, 0.2 - 1e-8, 0.4 + 5e-10, 0.4 + 1e-8, 0.3)
  out <- bdr_nn_outside_range(F, ref)[, j]; expect_identical(out, c(FALSE, TRUE, FALSE, TRUE, FALSE))
})

test_that("BDR_NN gives no range warning for a network with 8 tips, and still warns when a count is really outside the range of the model", {
  ref <- t(vapply(1:40, function(i) bdr_nn_features(make_net(100 + i)), numeric(69)))
  mod <- bdr_nn_build_model(test_path("nn_toy"), "species", ref, info = list(note = "toy"))
  # a model file as it is made from single-precision training files: limits rounded to single precision; the limits of the other numbers are opened
  mod$ref$min <- f32(mod$ref$min); mod$ref$max <- f32(mod$ref$max)
  net8 <- bdr_newick2net("(((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1);")      # a crown with exactly 8 tips
  expect_identical(sum(net8$nodes$type == "tip"), 8L)
  mod$ref$min[-1] <- -Inf; mod$ref$max[-1] <- Inf; mod$ref$min[1] <- f32(log(8)); mod$ref$max[1] <- f32(log(1000))
  r <- BDR_NN(net8, "species", model = mod, n_draws = 20, seed = 1)
  expect_false(any(grepl("outside the range of the training networks", r$warnings)))
  expect_identical(r$tips, 8L)
  # the same network, with a model whose smallest number of tips is 9: now it is outside the range (logS), and the message names logS
  mod9 <- mod; mod9$ref$min[1] <- f32(log(9))
  r9 <- BDR_NN(net8, "species", model = mod9, n_draws = 20, seed = 1)
  expect_true(any(grepl("outside the range of the training networks for 1 of the 69 summary numbers \\(logS\\)", r9$warnings)))
})
