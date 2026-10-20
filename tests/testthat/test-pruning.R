# Lookahead pruning of the interpretations of the nodes (see bdr_net_prepare): the rules only remove
# interpretations that would die later anyway, so the likelihood must not change.

interp <- function(net, prune, pars = c(0.5, 1, 0.2, 0.2, 0.5, 0.5, 40), nmax = 6) {
  ll <- bdr_loglik_net(pars, c(nmax = nmax, cond = 0, verbose = 0), net, 0L, "all0", prune = prune)
  c(ll = ll, h = .bdr_stats$max_interpretations)
}

test_that("pruning does not change the likelihood (simulated networks, several parameter values)", {
  set.seed(11)
  regimes <- list(c(0.5, 1, 0.2, 0.2, 0, 0.8, 40), c(0.5, 1, 0.2, 0.2, 0.8, 0, 40), c(0.5, 1, 0.2, 0.2, 0.5, 0.5, 40))
  nchk <- 0; ninf <- 0
  for (pars in regimes) {
    cnt <- 0; i <- 0
    while (cnt < 8 && i < 800) {
      i <- i + 1
      net <- bdr_sim(pars, age = 4)$tes
      if (sum(net$nodes$type == "tip") > 11 || nrow(net$reticulations) == 0) next
      # at the parameters of the simulation and at others, some of which make the network impossible
      for (p in list(pars, c(0.4, 2, 0.3, 0.1, 0.9, 0.3, 40), c(0.5, 1, 0.2, 0.2, 0, 0.5, 40), c(0.5, 1, 0.2, 0.2, 0.5, 0, 40))) {
        a <- interp(net, TRUE, p); b <- interp(net, FALSE, p)
        expect_equal(is.finite(a[["ll"]]), is.finite(b[["ll"]]))
        if (is.finite(a[["ll"]])) expect_equal(a[["ll"]], b[["ll"]], tolerance = 1e-8) else ninf <- ninf + 1
        expect_lte(a[["h"]], b[["h"]])                      # pruning never adds interpretations
        nchk <- nchk + 1
      }
      cnt <- cnt + 1
    }
  }
  expect_gt(nchk, 60); expect_gt(ninf, 0)                  # impossible cases were included
})

test_that("without hybridizations a single interpretation remains", {
  set.seed(5)
  n <- 0
  for (i in 1:60) {
    net <- bdr_sim(c(0.6, 1, 0.1, 0.1, 0, 0.5, 40), age = 4)$tes
    if (nrow(net$reticulations) < 2 || sum(net$nodes$type == "tip") > 14) next
    a <- interp(net, TRUE, c(0.6, 1, 0.1, 0.1, 0, 0.5, 40), nmax = 5)
    expect_equal(a[["h"]], 1)                               # every node has one interpretation
    expect_true(is.finite(a[["ll"]]))
    b <- interp(net, FALSE, c(0.6, 1, 0.1, 0.1, 0, 0.5, 40), nmax = 5)
    expect_gt(b[["h"]], 1)                                  # without pruning there are many
    expect_equal(a[["ll"]], b[["ll"]], tolerance = 1e-8)
    n <- n + 1
    if (n == 5) break
  }
  expect_gte(n, 3)
})

test_that("hybridizations keep their interpretations (the speciation and the subdivision reading are both possible)", {
  set.seed(6)
  n <- 0
  for (i in 1:80) {
    net <- bdr_sim(c(0.6, 1, 0.1, 0.1, 0.5, 0, 40), age = 4)$tes
    if (nrow(net$reticulations) < 3 || sum(net$nodes$type == "tip") > 14) next
    a <- interp(net, TRUE, c(0.6, 1, 0.1, 0.1, 0.5, 0, 40), nmax = 5); b <- interp(net, FALSE, c(0.6, 1, 0.1, 0.1, 0.5, 0, 40), nmax = 5)
    expect_equal(a[["ll"]], b[["ll"]], tolerance = 1e-8)
    n <- n + 1
    if (n == 4) break
  }
  expect_gte(n, 3)
})

test_that("rule 1: a child branch that enters an introgression node must be the subpopulation branch", {
  net <- intro_pair_net(5, 4, 3, 2)
  pr <- bdr_net_prepare(net, TRUE); no <- bdr_net_prepare(net, FALSE)
  ev <- function(p, node) p$events[[which(vapply(p$events, function(e) e$node, 0) == node)]]
  for (v in c(2, 3)) {                                              # the two subdivision nodes
    expect_false(ev(pr, v)$allow_S); expect_equal(length(ev(pr, v)$sub_ok), 1)
    expect_true(ev(no, v)$allow_S)                                  # without pruning the speciation reading is kept
  }
})

test_that("rule 2: the host lineage cannot branch before the subpopulation branch is used", {
  # root -> s1, s2.  s1 -> host (branches at age 3, before the introgression at age 2) and the subpopulation branch -> r.
  net <- make_test_net(c(5, 4, 3.5, 3, 2, 0, 0, 0), c("root", "subdivision", "subdivision", "speciation", "introgression", "tip", "tip", "tip"),
                       rbind(c(1, 2), c(1, 3), c(2, 4), c(2, 5), c(3, 8), c(3, 5), c(4, 6), c(4, 7)), 5)
  expect_true(bdr_net_prepare(net, TRUE)$impossible)
  expect_false(bdr_net_prepare(net, FALSE)$impossible)
  expect_equal(bdr_loglik(c(0.5, 1, 0.2, 0.2, 0.5, 0.5, 40), bdr_test_pars2(6), net), -Inf)
  expect_equal(bdr_loglik_net(c(0.5, 1, 0.2, 0.2, 0.5, 0.5, 40), bdr_test_pars2(6), net, 0L, "all0", prune = FALSE), -Inf)
})

test_that("rule 2 on a hybridization: the subdivision reading is dropped but the speciation reading stays", {
  # root -> s1, s2.  s1 -> host (branches at age 3) and a branch -> hybridization node r (age 2); s2 -> tip and a branch -> r.
  net <- make_test_net(c(5, 4, 3.5, 3, 2, 0, 0, 0, 0), c("root", "subdivision", "subdivision", "speciation", "hybridization", "tip", "tip", "tip", "tip"),
                       rbind(c(1, 2), c(1, 3), c(2, 4), c(2, 5), c(3, 8), c(3, 5), c(4, 6), c(4, 7), c(5, 9)), 5)
  pr <- bdr_net_prepare(net, TRUE)
  e2 <- pr$events[[which(vapply(pr$events, function(e) e$node, 0) == 2)]]
  expect_true(e2$allow_S); expect_equal(length(e2$sub_ok), 0)       # s1 can only be a speciation
  expect_false(isTRUE(pr$impossible))
  p <- c(0.5, 1, 0.2, 0.2, 0.5, 0.5, 40)
  l1 <- interp(net, TRUE, p)[["ll"]]; l0 <- interp(net, FALSE, p)[["ll"]]
  expect_true(is.finite(l1)); expect_equal(l1, l0, tolerance = 1e-8)
})

test_that("rule 3: an introgression whose parent is not a branching node has likelihood 0 at once", {
  net <- make_test_net(c(5, 4, 2, 0), c("root", "subdivision", "introgression", "tip"),
                       rbind(c(1, 2), c(1, 3), c(2, 4), c(2, 3)), 5)             # one parent is the root
  expect_true(bdr_net_prepare(net, TRUE)$impossible)
  expect_equal(bdr_loglik(c(0.5, 1, 0.2, 0.2, 0.5, 0.5, 40), bdr_test_pars2(6), net), -Inf)
})
