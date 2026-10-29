# Reading a network in Extended Newick format (bdr_newick2net) and writing it (bdr_net2newick), and the check of a network
# (bdr_network_check).  A network that is written and read back must have the same likelihood.

test_that("a hybridization is read into subdivisions, a hybridization node with two parents, and the hybrid species", {
  net <- bdr_newick2net("((A:2,(B:1)#H1:1):1,(#H1:1,C:2):1);")
  expect_s3_class(net, "bdrnet")
  expect_equal(net$age, 3)
  expect_equal(sum(net$nodes$type == "tip"), 3)
  expect_equal(sum(net$nodes$type == "subdivision"), 2)                  # the two parents subdivided at age 2
  expect_equal(nrow(net$reticulations), 1)
  expect_equal(net$reticulations$type, "hybridization")
  expect_equal(net$reticulations$child_label, "B")                        # the hybrid species
  expect_equal(net$reticulations$age, 1)
  expect_true(isTRUE(bdr_network_check(net)))
  expect_equal(bdr_net2newick(net), "((A:2,(B:1)#H1:1):1,(#H1:1,C:2):1);")
})

test_that("an introgression is written with a dummy leaf, read without it, and has no child", {
  net <- bdr_newick2net("((A:2,(i1:0)#LGT1:0):3,(B:2,#LGT1:0):3);")
  expect_equal(net$reticulations$type, "introgression")
  expect_true(is.na(net$reticulations$child))
  expect_setequal(net$nodes$label[net$nodes$type == "tip"], c("A", "B"))   # the dummy leaf i1 is removed
  expect_equal(sum(net$nodes$type == "attachment"), 2)                     # one on each lineage that takes part
  expect_equal(net$reticulations$age, 2)
  expect_true(isTRUE(bdr_network_check(net)))
  expect_equal(bdr_net2newick(net), "((A:2,(i1:0)#LGT1:0):3,(B:2,#LGT1:0):3);")
})

test_that("in version 1.0.0 only the branches into an introgression node have length zero", {
  # parents that continue (the convention of versions 0.2.9 to 0.3.3): there is no subdivision node, so it is refused
  net <- bdr_newick2net("((A:2,(H:2)#H1:0):3,(B:2,#H1:0):3);")
  expect_error(bdr_network_check(net), "length zero but does not end in an introgression node")
  # an introgression needs both branches of length zero
  bad <- bdr_newick2net("((A:4,(i1:0)#LGT1:2):1,(B:3,#LGT1:1):2);")      # it can be read ...
  expect_equal(bad$reticulations$type, "introgression")
  expect_error(bdr_network_check(bad), "positive length")                # ... but is not valid
})

test_that("a tree without reticulations, with a stem and with a given age, can be read", {
  tree <- bdr_newick2net("((A:1,B:1):1,C:2);")
  expect_equal(tree$age, 2)
  expect_equal(nrow(tree$reticulations), 0)
  expect_equal(sum(tree$nodes$type == "tip"), 3)
  stem <- bdr_newick2net("((A:1,B:1):1,C:2):1;")                           # root branch length: a stem
  expect_equal(stem$age, 3)
  expect_equal(sum(stem$edges$from == stem$root), 1)
  expect_equal(bdr_newick2net("((A:1,B:1):1,C:2);", age = 2)$age, 2)
  expect_error(bdr_newick2net("((A:1,B:1):1,C:2);", age = 5), "age of the root")
})

test_that("the reader accepts a file and skips comment lines", {
  path <- tempfile(fileext = ".nwk"); on.exit(unlink(path))
  writeLines(c("# a comment", "# another comment", "((A:2,(B:1)#H1:1):1,", "(#H1:1,C:2):1);"), path)
  net <- bdr_newick2net(path)
  expect_equal(nrow(net$reticulations), 1)
  expect_equal(net$age, 3)
})

test_that("wrong input is refused with a clear message", {
  expect_error(bdr_newick2net(1), "character string")
  expect_error(bdr_newick2net("((A:2,B:2):1,C:3)"), "semicolon")
  expect_error(bdr_newick2net("A:2;"), "opening parenthesis")
  expect_error(bdr_newick2net("((A,B:1):1,C:2);"), "needs a length")
  # not time-scaled: the two paths to the reticulation node differ in length
  expect_error(bdr_newick2net("((A:2,(B:1)#H1:1):1,(#H1:1,C:2):2);"), "not time-scaled")
  expect_error(bdr_newick2net("((A:2,(B:1)#X1:1):1,(#X1:1,C:2):1);"), "Unknown reticulation label")
  # the node of a reticulation must be written in full once
  expect_error(bdr_newick2net("((A:2,#H1:1):1,(#H1:1,C:2):1);"), "only as a leaf")
  expect_error(bdr_newick2net("((A:2,(B:1)#H1:1):1,((C:1)#H1:1,D:2):1);"), "in full twice")
  # a hybrid is a node with a child: the hybridization comes before the hybrid species
  expect_error(bdr_newick2net("((A:2,B#H1:1):1,(#H1:1,C:2):1);"), "has no child")
  # an introgression node has no child, or only the dummy leaf of length zero
  expect_error(bdr_newick2net("((A:4,(i1:1)#LGT1:2):1,(B:3,#LGT1:1):2);"), "branch length 0")
  expect_error(bdr_newick2net("((A:4,(i1:0,i2:0)#LGT1:2):1,(B:3,#LGT1:1):2);"), "more than one child")
})

test_that("a tip at a positive age is extinct and is refused by bdr_network_check", {
  net <- bdr_newick2net("((A:2,(B:1)#H1:1):1,(#H1:1,C:1):1);")             # C ends 1 time unit before the present
  expect_equal(net$nodes$type[net$nodes$label == "C"], "extinct")
  expect_error(bdr_network_check(net))
})

test_that("bdr_loglik needs a network of class bdrnet with extant species only", {
  expect_error(bdr_loglik(pars_eq, bdr_test_pars2(4), list(events = 1)), "bdrnet")
  expect_error(bdr_network_check(1), "bdrnet")
  net <- make_test_net(c(3, 0, 0.5), c("root", "tip", "extinct"), c(1, 1), c(2, 3), 3)
  expect_error(bdr_loglik(pars_eq, bdr_test_pars2(4), net), "extant")
})

test_that("a network that is written and read back has the same likelihood", {
  set.seed(5)
  pars <- c(1.0, 1.5, 0.2, 0.3, 0.4, 0.3, 8)
  ntested <- 0
  for (soc in c(2, 1)) for (i in 1:80) {
    sim <- bdr_sim(pars, age = 1.5, soc = soc)
    ntips <- sum(sim$tes$nodes$type == "tip")
    if (ntips > 5 || nrow(sim$tes$reticulations) == 0) next
    back <- bdr_newick2net(sim$newick_tes)
    expect_true(isTRUE(bdr_network_check(back)))
    expect_equal(back$age, sim$tes$age, tolerance = 1e-6)            # branch lengths are written with 8 digits
    expect_equal(sum(back$nodes$type == "tip"), ntips)
    expect_equal(sort(back$reticulations$type), sort(sim$tes$reticulations$type))
    expect_equal(sort(back$nodes$age), sort(sim$tes$nodes$age), tolerance = 1e-6)
    p2 <- bdr_test_pars2(10)
    expect_equal(bdr_loglik(pars, p2, back), bdr_loglik(pars, p2, sim$tes), tolerance = 1e-6)
    ntested <- ntested + 1
    if (ntested %% 4 == 0) break
  }
  expect_gte(ntested, 6)
})

test_that("the example networks are valid, have finite likelihoods and are read back with the same likelihood", {
  pars <- c(0.4, 0.6, 0.1, 0.1, 0.3, 0.3, 30)
  for (net in list(bdr_example_network_fig1_left(), bdr_example_network_introgression())) {
    expect_true(bdr_network_check(net))
    expect_true(is.finite(bdr_loglik(pars, bdr_test_pars2(6), net)))
    back <- bdr_newick2net(bdr_net2newick(net))
    expect_equal(bdr_loglik(pars, bdr_test_pars2(6), back), bdr_loglik(pars, bdr_test_pars2(6), net), tolerance = 1e-6)
  }
  expect_equal(bdr_example_network_fig1_left()$reticulations$type, "hybridization")
  expect_equal(bdr_example_network_introgression()$reticulations$type, "introgression")
})

test_that("the published networks in the package: four are valid in version 1.0.0, two need subdivision times", {
  dir <- system.file("extdata", "networks", package = "BDR")
  skip_if(!nzchar(dir), "the published networks are not installed")
  files <- list.files(dir, pattern = "\\.nwk$", full.names = TRUE)
  expect_equal(length(files), 6)
  for (f in files) {
    net <- bdr_newick2net(f)
    expect_gte(nrow(net$reticulations), 1)
    if (grepl("melampodium|wheat", f)) {                     # the parents of the hybridizations continue in the source
      expect_error(bdr_network_check(net), "does not end in an introgression node", info = basename(f))
    } else {
      expect_true(isTRUE(bdr_network_check(net)), info = basename(f))
      pars <- c(0.5, 0.5, 0.1, 0.1, 0.2, 0.2) / net$age                # rates in units of the root age
      ll <- bdr_loglik(c(pars, 50), bdr_test_pars2(sum(net$nodes$type == "tip") + 3), net)
      expect_true(is.finite(ll), info = basename(f))
    }
  }
})

test_that("hybridization and introgression are different events", {
  pars_i <- c(1.0, 1.5, 0.1, 0.1, 0, 0.5, 30); pars_h <- c(1.0, 1.5, 0.1, 0.1, 0.5, 0, 30)
  hyb <- bdr_example_network_fig1_left(); intro <- bdr_example_network_introgression()
  expect_true(is.finite(bdr_loglik(pars_i, bdr_test_pars2(6), intro)))
  expect_equal(bdr_loglik(pars_h, bdr_test_pars2(6), intro), -Inf)
  expect_true(is.finite(bdr_loglik(pars_h, bdr_test_pars2(6), hyb)))
  expect_equal(bdr_loglik(pars_i, bdr_test_pars2(6), hyb), -Inf)
})

test_that("the package self-test passes", {
  res <- NULL
  utils::capture.output(res <- bdr_selftest())
  expect_true(res)
})
