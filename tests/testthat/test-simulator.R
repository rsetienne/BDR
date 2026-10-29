# The simulator bdr_sim() of version 1.0.0: structure of the networks, reproducibility, and the numbers of species
# against the chain of the numbers of 0- and 1-species.

test_that("simulated networks are valid and consistent with the species table", {
  set.seed(1)
  sets <- list(pars_eq, pars_neq, c(0.8, 1, 0, 0.3, 0.2, 0.2, 1e6), c(0.8, 0, 0.2, 0.3, 0.3, 0.3, 10), c(2, 3, 0.1, 0.1, 0.1, 0.1, 6))
  for (pars in sets) for (soc in 1:2) for (i in 1:12) {
    sim <- bdr_sim(pars, age = 1.5, soc = soc)
    tes <- sim$tes; tas <- sim$tas
    expect_true(bdr_network_check(tes))
    expect_s3_class(tes, "bdrnet"); expect_s3_class(tas, "bdrnet")
    # one tip per extant species; every tip of tes at the present
    nextant <- sum(sim$L$death_age == -1)
    expect_equal(sum(tes$nodes$type == "tip"), nextant)
    expect_true(all(tes$nodes$age[tes$nodes$type == "tip"] == 0))
    # the root has one child (stem) or two (crown); every other node of tes has a degree that fits its type
    expect_equal(sum(tes$edges$from == tes$root), soc)
    cn <- net_counts(tes)
    expect_equal(unname(cn["hyb"]), sum(tes$reticulations$type == "hybridization"))
    expect_equal(unname(cn["intro"]), sum(tes$reticulations$type == "introgression"))
    # the branching times of the extant network: one per subdivision node, and the crown age
    expect_equal(length(sim$brts), unname(cn["subd"]) + (soc == 2))
    expect_equal(sort(sim$brts, decreasing = TRUE), sim$brts)
    # branch lengths are differences of node ages and are positive except for the branches into an introgression node
    ed <- tes$edges; len <- tes$nodes$age[ed$from] - tes$nodes$age[ed$to]
    expect_true(all(len >= -1e-12))
    into_intro <- tes$nodes$type[ed$to] == "introgression"
    expect_true(all(len[into_intro] < 1e-12)); expect_true(all(len[!into_intro] > 0))
    # the network of all lineages contains the extinct species too
    expect_gte(nrow(tas$nodes), nrow(tes$nodes))
    expect_true(is.character(sim$newick_tes) && is.character(sim$newick_tas))
  }
})

test_that("the divergence time of the two species of a speciation is the time of the last subdivision of the parent", {
  set.seed(2)
  found <- 0
  for (i in 1:80) {
    sim <- bdr_sim(c(1.2, 1.5, 0.1, 0.4, 0.2, 0.2, 1e6), age = 1.5)
    ev <- sim$events
    for (k in which(ev$event == "speciation")) {
      parent <- ev$species1[k]; child <- ev$species2[k]
      sub_ages <- ev$age[ev$event == "subdivision" & ev$species1 == parent & ev$age > ev$age[k]]
      expect_gt(length(sub_ages), 0)
      expect_equal(sim$L$birth_age[sim$L$species == child], min(sub_ages))
      found <- found + 1
    }
    if (found >= 25) break
  }
  expect_gte(found, 10)
})

test_that("the simulator is reproducible and 7 parameters equal 11 parameters with equal rates", {
  p7 <- c(1.0, 1.5, 0.2, 0.3, 0.4, 0.3, 8)
  set.seed(9); a <- bdr_sim(p7, age = 1.5)
  set.seed(9); b <- bdr_sim(p7, age = 1.5)
  set.seed(9); d <- bdr_sim(c(p7, 0.4, 0.4, 0.3, 0.3), age = 1.5)
  expect_identical(a$newick_tes, b$newick_tes)
  expect_identical(a$newick_tes, d$newick_tes)
  expect_error(bdr_sim(c(p7, 1), age = 1.5))
  expect_error(bdr_sim(replace(p7, 3, -1), age = 1.5))
})

test_that("the numbers of extant species in simulations are those of the chain of the numbers of 0- and 1-species", {
  skip_on_cran()
  pars <- pars_neq; T <- 1.2; nsim <- 5000
  for (soc in 1:2) {
    set.seed(30 + soc)
    n <- vapply(seq_len(nsim), function(i) { g <- bdr_sim_once(pars, T, soc); if (is.null(g)) 0L else as.integer(g$n_extant) }, 1L)
    ch <- chain_species(pars, T, start = c(soc, 0), M = 16)
    for (k in 0:4) {
      pk <- sum(ch$p[rowSums(ch$st) == k]); phat <- mean(n == k)
      expect_lt(abs(phat - pk) / sqrt(pk * (1 - pk) / nsim), 4)
    }
  }
})
