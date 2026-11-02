# The C++ simulator and pruning of version 1.0.4 against the R versions (bdr_sim_once_R, bdr_make_net_R, bdr_retic_table_R).
# The R versions are the reference: they were written from the description of the model, independently of the likelihood and of the C++ code.

sets_cpp <- list(c(0.8, 1, 0.2, 0.3, 0.3, 0.3, 10), c(2, 3, 0.1, 0.1, 0.1, 0.1, 6), c(30, 200, 1, 5, 0.05, 0.02, 40),
                 c(1.2, 1.5, 0.1, 0.4, 0.2, 0.2, 1e6), c(10, 30, 2, 3, 1, 0.5, 20))

test_that("the C++ pruning gives exactly the network of the R pruning, on the same graphs", {
  set.seed(101)
  nret <- 0
  for (pars in sets_cpp) for (dd in c("population", "species")) for (soc in 1:2) for (i in 1:4) {
    g <- if (i %% 2) bdr_sim_once_R(pars, 1.5, soc, dd) else bdr_sim_once(pars, 1.5, soc, dd, engine = "cpp")
    if (is.null(g)) next
    for (ext in c(TRUE, FALSE)) {
      a <- bdr_make_net(g, 1.5, ext, engine = "cpp"); b <- bdr_make_net_R(g, 1.5, ext)
      expect_identical(a$nodes, b$nodes); expect_identical(a$edges, b$edges)
      expect_equal(a$reticulations, b$reticulations, ignore_attr = TRUE)
      expect_identical(a$reticulations$child_label, b$reticulations$child_label)
      expect_equal(bdr_retic_table(b), bdr_retic_table_R(b), ignore_attr = TRUE)
      nret <- nret + nrow(b$reticulations)
    }
  }
  expect_gt(nret, 100)
})

test_that("the C++ simulator is reproducible with set.seed, and its graphs are valid", {
  p <- c(1.0, 1.5, 0.2, 0.3, 0.4, 0.3, 8)
  set.seed(9); a <- bdr_sim(p, age = 1.5); set.seed(9); b <- bdr_sim(p, age = 1.5)
  expect_identical(a$newick_tes, b$newick_tes)
  set.seed(10)
  for (dd in c("population", "species")) for (i in 1:15) {
    g <- bdr_sim_once(p, 1.5, 2, dd)
    if (is.null(g)) next
    expect_true(all(g$edges$from < g$edges$to))                     # ids are in topological order
    expect_equal(sum(g$nodes$type == "tip"), g$n_extant)
    expect_equal(sum(g$L$death_age == -1), g$n_extant)
    expect_equal(sum(g$retic$type == "hybridization") + sum(g$events$event == "speciation") + 2, nrow(g$L))   # every species is a crown species, a speciation or a hybrid
  }
})

test_that("the fast path bdr_sim_tes() is consistent with the network it returns", {
  set.seed(11)
  for (dd in c("population", "species")) for (pars in sets_cpp[c(1, 3, 5)]) for (i in 1:10) {
    s <- bdr_sim_tes(pars, age = 1.5, soc = 2, dd_type = dd)
    expect_equal(s$status, "ok")
    tes <- s$tes
    expect_true(bdr_network_check(tes))
    expect_equal(s$n_extant, sum(tes$nodes$type == "tip"))
    expect_equal(s$n_hyb_visible, sum(tes$reticulations$type == "hybridization"))
    expect_equal(s$n_intro_visible, sum(tes$reticulations$type == "introgression"))
    expect_lte(s$n_hyb_visible, s$n_hyb_history); expect_lte(s$n_intro_visible, s$n_intro_history)
    expect_equal(sum(tes$edges$from == tes$root), 2)
  }
  # no surviving clade: extinction much faster than anything else
  s <- bdr_sim_tes(c(0.1, 0.1, 50, 0.1, 0, 0, 10), age = 1.5, maxtries = 5)
  expect_equal(s$status, "no surviving clade"); expect_equal(s$tries, 5)
  # time limit
  s <- bdr_sim_tes(c(40, 500, 0.5, 5, 0.5, 0.5, 400), age = 1, time_limit = 1e-6)
  expect_equal(s$status, "time limit")
  expect_error(bdr_sim_tes(c(1, 1, 1), age = 1))
})

test_that("the diversity dependence is respected: the number of species never exceeds K", {
  set.seed(12)
  for (dd in c("population", "species")) {
    n <- vapply(1:300, function(i) bdr_sim_tes(c(5, 20, 0.3, 1, 0.3, 0.3, 7), age = 1, dd_type = dd)$n_extant, 1)
    expect_lte(max(n), 7)
    expect_gte(max(n), 5)                                              # and the capacity is reached
  }
})

test_that("the C++ and the R simulator give the same distributions (numbers of species, reticulations, times)", {
  skip_on_cran()
  nsim <- 800
  one <- function(pars, dd, eng) {
    s <- bdr_sim(pars, age = 1.5, dd_type = dd, engine = eng); r <- s$reticulations; h <- r$type == "hybridization"
    c(tips = sum(s$tes$nodes$type == "tip"), nh = sum(h), nhv = sum(h & r$in_tes), niv = sum(!h & r$in_tes),
      brt = if (length(s$brts) > 1) mean(s$brts[-1]) else NA_real_, ext = sum(s$tas$nodes$type == "extinct"))
  }
  for (dd in c("population", "species")) for (pars in sets_cpp[c(1, 3, 5)]) {
    set.seed(21); R <- t(vapply(seq_len(nsim), function(i) one(pars, dd, "R"), numeric(6)))
    set.seed(22); C <- t(vapply(seq_len(nsim), function(i) one(pars, dd, "cpp"), numeric(6)))
    for (j in colnames(R)) {
      x <- R[, j]; y <- C[, j]
      if (sd(c(x, y), na.rm = TRUE) == 0) next
      expect_gt(t.test(x, y)$p.value, 1e-4)
      expect_gt(suppressWarnings(ks.test(x, y)$p.value), 1e-4)
    }
  }
})
