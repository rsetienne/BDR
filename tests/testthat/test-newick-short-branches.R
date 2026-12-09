# BDR_newick2net() keeps short positive branches (since 1.0.20).  Up to 1.0.19 a branch into a reticulation node that was shorter than
# tol * root age (tol = 1e-6) was set to zero, also when the node was a hybridization node, and the network was then rejected by
# BDR_network_check(); and an internal node younger than tol * root age was moved to the present, so that its branches to the tips became zero.

branch_lengths <- function(net) setNames(net$nodes$age[net$edges$from] - net$nodes$age[net$edges$to], paste(net$edges$from, net$edges$to))

test_that("a short positive branch into a hybridization node keeps its length (the example of the bug report)", {
  net <- BDR_newick2net("((A:1.0000005,(B:1)#H1:0.0000005):1.9999995,(#H1:1,C:2):1);")
  expect_true(BDR_network_check(net))
  h <- which(net$nodes$type == "hybridization"); par <- net$edges$from[net$edges$to == h]
  expect_identical(sort(net$nodes$type[par]), c("subdivision", "subdivision"))     # no "attachment": that is for introgressions only
  len <- net$nodes$age[par] - net$nodes$age[h]
  expect_equal(min(len), 5e-7, tolerance = 1e-6); expect_equal(max(len), 1, tolerance = 1e-12)
  expect_equal(net$nodes$age[h], 1, tolerance = 1e-12)
  expect_true(is.finite(BDR_loglik(c(1, 2, 0.1, 0.1, 0.1, 0.1, 20), pars2 = c(12, 0, 0, 0, 1e-10), net = net, dd_type = "species")))
  # written back and read again: the same network
  back <- BDR_newick2net(BDR_net2newick(net))
  expect_equal(back$nodes$age, net$nodes$age, tolerance = 1e-12); expect_identical(back$nodes$type, net$nodes$type)
})

test_that("an internal node close to the present keeps its age, so its short branches to the tips keep their length", {
  net <- BDR_newick2net("((A:0.0000005,B:0.0000005):2.9999995,C:3);")
  expect_true(BDR_network_check(net))
  expect_equal(sort(branch_lengths(net))[1:2], c(5e-7, 5e-7), tolerance = 1e-6, ignore_attr = TRUE)
  expect_true(all(net$nodes$age[net$nodes$type == "tip"] == 0))
})

test_that("when the two paths to a hybridization node differ by about the length of a short branch, the node is put at the end of the longer path", {
  # path through the left parent: 1 + 1 = 2; through the right parent: 1.9999998 + 0.0000005 = 2.0000003 (difference 3e-7, within the tolerance)
  net <- BDR_newick2net("((A:2,(B:1)#H1:1):1,(#H1:0.0000005,C:1.0000002):1.9999998);")
  expect_true(BDR_network_check(net))
  h <- which(net$nodes$type == "hybridization"); par <- net$edges$from[net$edges$to == h]
  len <- sort(net$nodes$age[par] - net$nodes$age[h])
  expect_equal(len[1], 5e-7, tolerance = 1e-6)                    # the short branch keeps its written length (with the first path it would be 2e-7)
  expect_equal(len[2], 1 + 3e-7, tolerance = 1e-9)                # the other branch takes up the difference
  # a difference that is small compared with the branches (3e-7 against branches of length 1): the first path is used, as before (age 3 - 2 = 1)
  net2 <- BDR_newick2net("((A:2,(B:1)#H1:1):1,(#H1:1.0000003,C:2):1);")
  expect_equal(net2$nodes$age[net2$nodes$type == "hybridization"], 1, tolerance = 1e-12)
})

test_that("unchanged: a branch of length zero into a hybridization node is still refused, and the branches into an introgression node are still set to zero", {
  net <- BDR_newick2net("((A:1,(B:1)#H1:0):2,(#H1:1,C:2):1);")
  expect_error(BDR_network_check(net), "has length zero but does not end in an")
  # an introgression whose attachment branches come out slightly positive (one is written as 1e-9): the attachment gets the age of the introgression
  net3 <- BDR_newick2net("((A:2,(i1:0)#LGT1:0.000000001):3,(B:2,#LGT1:0):3);")
  expect_true(BDR_network_check(net3))
  i <- which(net3$nodes$type == "introgression"); att <- net3$edges$from[net3$edges$to == i]
  expect_identical(net3$nodes$type[att], c("attachment", "attachment")); expect_true(all(net3$nodes$age[att] == net3$nodes$age[i]))
})
