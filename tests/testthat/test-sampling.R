# Incomplete sampling of the extant species in the simulators (sampling_fraction, new in 1.0.17)

test_that("sampling_fraction = 1 is the default and uses no extra random numbers", {
  pars <- c(3, 10, 0.3, 1, 0.3, 0.3, 40)
  for (eng in c("cpp", "R")) {
    set.seed(7); a <- BDR_sim(pars, age = 1, dd_type = "species", engine = eng)
    set.seed(7); b <- BDR_sim(pars, age = 1, dd_type = "species", engine = eng, sampling_fraction = 1)
    expect_identical(a$newick_tas, b$newick_tas)
    expect_identical(a$n_missing, 0L)
  }
  set.seed(8); a <- BDR_sim_tes(pars, age = 1, dd_type = "species", maxtries = 1000)
  set.seed(8); b <- BDR_sim_tes(pars, age = 1, dd_type = "species", maxtries = 1000, sampling_fraction = 1)
  expect_identical(BDR_net2newick(a$tes), BDR_net2newick(b$tes))
  expect_equal(a$n_sampled, a$n_extant)
})

test_that("species that are not in the sample are in tas (label m) and not in tes", {
  pars <- c(3, 10, 0.3, 1, 0.3, 0.3, 40)
  for (eng in c("cpp", "R")) {
    for (i in 1:15) {
      set.seed(100 + i)
      sim <- BDR_sim(pars, age = 1.2, dd_type = "species", engine = eng, sampling_fraction = 0.5)
      tips_tes <- sim$tes$nodes$label[sim$tes$nodes$type == "tip"]
      tips_tas <- sim$tas$nodes$label[sim$tas$nodes$type == "tip"]
      miss <- unique(sim$tas$nodes$label[sim$tas$nodes$type == "missing"])
      expect_setequal(tips_tes, tips_tas)
      expect_length(miss, sim$n_missing)
      expect_equal(length(tips_tes) + sim$n_missing, sim$n_extant)
      expect_true(all(grepl("^m[0-9]+$", miss)))
      expect_false(any(sim$tes$nodes$type == "missing"))
      expect_equal(sum(sim$tes$edges$from == sim$tes$root), 2)       # both crown lineages have sampled species
      expect_true(all(abs(sim$tas$nodes$age[sim$tas$nodes$type == "missing"]) < 1e-12))
    }
  }
})

test_that("the C++ and the R pruning give the same network when species are missing", {
  pars <- c(3, 10, 0.3, 1, 0.3, 0.3, 40)
  n <- 0
  for (i in 1:40) {
    set.seed(200 + i)
    g <- BDR_sim_once(pars, 1.2, 2, "species", engine = "cpp", sampling_fraction = 0.6)
    if (is.null(g) || g$n_sampled < 2) next
    a <- BDR_make_net(g, 1.2, TRUE, engine = "cpp"); b <- BDR_make_net(g, 1.2, TRUE, engine = "R")
    expect_identical(BDR_net2newick(a), BDR_net2newick(b)); n <- n + 1
  }
  expect_gt(n, 10)
})

test_that("the share of sampled species is the sampling fraction (both engines)", {
  pars <- c(3, 10, 0.2, 1, 0.1, 0.1, 80)
  for (eng in c("cpp", "R")) {
    n <- if (eng == "R") 30 else 200; r <- c(0, 0)
    set.seed(9)
    for (i in 1:n) { g <- BDR_sim_once(pars, 1.5, 1, "species", engine = eng, sampling_fraction = 0.4); if (!is.null(g)) r <- r + c(g$n_sampled, g$n_extant) }
    expect_lt(abs(r[1] / r[2] - 0.4), 4 * sqrt(0.4 * 0.6 / r[2]))
  }
})

test_that("the fast path returns the numbers of sampled and of all extant species", {
  pars <- c(3, 10, 0.3, 1, 0.3, 0.3, 40)
  for (i in 1:20) {
    set.seed(300 + i)
    s <- BDR_sim_tes(pars, age = 1.2, dd_type = "species", maxtries = 1000, sampling_fraction = 0.7)
    if (s$status != "ok") next
    expect_equal(sum(s$tes$nodes$type == "tip"), s$n_sampled)
    expect_lte(s$n_sampled, s$n_extant)
    expect_equal(sum(s$tes$edges$from == s$tes$root), 2)
  }
})

test_that("invalid sampling fractions are refused", {
  pars <- c(3, 10, 0.3, 1, 0.3, 0.3, 40)
  for (v in list(0, -0.1, 1.2, NA_real_, c(0.5, 0.6), "a")) {
    expect_error(BDR_sim(pars, age = 1, sampling_fraction = v), "sampling_fraction")
    expect_error(BDR_sim_tes(pars, age = 1, sampling_fraction = v), "sampling_fraction")
  }
})
