# The state space of the likelihood: the index of a state, the number of subpopulations of a state.

test_that("the index of the identity map of the states is the identity", {
  for (cfg in list(list(rad = integer(0), L = 0L), list(rad = 2L, L = 2L), list(rad = c(2L, 5L), L = 3L), list(rad = c(5L, 5L, 2L), L = 1L))) {
    nmax <- 4L
    tb <- BDR_state_table(cfg$rad, cfg$L, nmax)
    idx <- BDR_dst(cfg$rad, cfg$L, nmax, tb$dig, tb$a0, tb$q, tb$n0, tb$n1, tb$d)
    expect_identical(idx, seq_len(tb$d))
    expect_equal(tb$d, BDR_state_dim(cfg$rad, cfg$L, nmax))
  }
})

test_that("the number of subpopulations of a state is counted correctly", {
  tb <- BDR_state_table(c(2L, 5L), 3L, 3L)
  # every state: Z lone 0-species, Hp 1-species with a hidden partner, Qt pending pairs, n0 and n1 unobserved species
  expect_equal(tb$N, tb$Z + 2L * tb$Hp + 2L * tb$Qt + tb$n0 + 2L * tb$n1)
  expect_equal(tb$nsp0 + tb$nsp1, tb$Z + tb$Hp + tb$Qt + tb$n0 + tb$n1)
  # every state has the same number of lineages: 3 pooled, 1 single and 2 in the pair (a pending pair is one species)
  nlin <- tb$Z + tb$Hp + 2L * tb$Qt
  expect_true(all(nlin == 6L))
})

test_that("pending pairs and independent lineages are distinguished in the digit of a pair", {
  tb <- BDR_state_table(5L, 0L, 1L)
  pend <- tb$dig[[1]] == 4L
  expect_equal(unique(tb$Qt[pend]), 1L); expect_equal(unique(tb$Qt[!pend]), 0L)
  expect_equal(unique(tb$Z[pend]), 0L)
  expect_equal(tb$Hp[tb$dig[[1]] == 3L][1], 2L)                              # both lineages have a hidden partner
  expect_equal(tb$Z[tb$dig[[1]] == 0L][1], 2L)                               # both are lone 0-species
})
