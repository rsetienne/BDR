# The fraction of the tips below each hybridization node (3 of the 69 summary numbers) is computed in two ways since 1.0.19: a search down the network from every
# hybridization node (the old way, kept for ordinary networks) and bit sets built from the children upwards in one pass (BDR_nn_tips_below, for networks with very
# many hybridizations, where the search took days).  The two must give exactly the same summary numbers.

test_that("BDR_nn_tips_below counts every tip once, also when it can be reached along two paths", {
  # 1 -> 2, 3;  2 -> 4 (tip), 5 (hybrid);  3 -> 5, 6 (tip);  5 -> 7 (tip), 8;  8 -> 9 (tip), 10 (tip).  Node 5 has two parents; below node 1 there are 5 tips.
  from <- c(1, 1, 2, 2, 3, 3, 5, 5, 8, 8); to <- c(2, 3, 4, 5, 5, 6, 7, 8, 9, 10); n <- 10
  is_tip <- seq_len(n) %in% c(4, 6, 7, 9, 10)
  expect_equal(BDR_nn_tips_below(from, to, n, is_tip, 1:10), c(5, 4, 4, 1, 3, 1, 1, 2, 1, 1))
  expect_equal(BDR_nn_tips_below(from, to, n, is_tip, c(5, 2)), c(3, 4))
  # the node numbers need not be in a topological order
  perm <- c(7, 3, 9, 1, 10, 2, 8, 5, 4, 6); f2 <- perm[from]; t2 <- perm[to]; tip2 <- logical(n); tip2[perm[is_tip]] <- TRUE
  expect_equal(BDR_nn_tips_below(f2, t2, n, tip2, perm[c(1, 5, 8)]), c(5, 3, 2))
  # more than 31 tips (several integers per bit set): a caterpillar with 70 tips and one hybrid node
  m <- 70; f3 <- c(); t3 <- c(); nxt <- m + 1                       # tips 1..m, internal nodes m+1, ...
  spine <- nxt; for (i in 1:(m - 1)) { f3 <- c(f3, spine, spine); t3 <- c(t3, i, spine + 1); spine <- spine + 1 }
  t3[length(t3)] <- m; n3 <- spine - 1
  cnt <- BDR_nn_tips_below(f3, t3, n3, seq_len(n3) <= m, (m + 1):n3)
  expect_equal(cnt, m:2)
})

test_that("the summary numbers are exactly the same with the search and with the bit sets", {
  set.seed(11); nets <- list()
  for (i in 1:24) {
    dd <- if (i %% 2) "species" else "population"; f <- c(1, 0.7, 0.4)[i %% 3 + 1]
    eta <- c(0.2, 1, 3)[i %% 3 + 1]                                   # up to very many reticulations
    s <- BDR_sim_tes(c(20, 60, 1, 3, eta, eta / 3, 60), age = 1.5, soc = 2, dd_type = dd, maxtries = 1000, sampling_fraction = f)
    if (s$status == "ok" && s$n_sampled >= 3) nets[[length(nets) + 1]] <- s$tes
  }
  expect_gt(length(nets), 15)
  nh <- vapply(nets, function(x) sum(x$nodes$type == "hybridization"), 0); expect_gt(max(nh), 200); expect_gt(sum(nh > 0), 10)
  for (net in nets) {
    a <- BDR_nn_features_core(net, net$age, Inf); b <- BDR_nn_features_core(net, net$age, 0)
    expect_identical(a, b); expect_identical(BDR_nn_features(net), a)
  }
  for (f in list.files(system.file("extdata", "networks", package = "BDR"), "nwk$", full.names = TRUE)) {
    net <- BDR_newick2net(f); expect_identical(BDR_nn_features_core(net, net$age, Inf), BDR_nn_features_core(net, net$age, 0))
  }
})

test_that("a network with thousands of hybridizations: the bit sets are used, give the same numbers as the search, and are fast", {
  set.seed(3); s <- BDR_sim_tes(c(60, 1600, 1, 16, 2, 0, 400), age = 1, soc = 2, dd_type = "species", maxtries = 1000)
  expect_identical(s$status, "ok"); nh <- sum(s$tes$nodes$type == "hybridization"); expect_gt(nh, 3000)
  expect_gt(as.numeric(nh) * nrow(s$tes$nodes), BDR_nn_bfs_limit)    # the default uses the bit sets for this network
  t0 <- proc.time()[[3]]; f <- BDR_nn_features(s$tes); expect_lt(proc.time()[[3]] - t0, 10)
  expect_identical(f, BDR_nn_features_core(s$tes, s$tes$age, Inf))    # the search (about 4 seconds here) gives the same numbers
  expect_true(all(is.finite(f))); expect_true(f[["hchild_mean"]] > 0 && f[["hchild_max"]] <= 1)
})
