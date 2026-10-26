# Structure of simulated networks and of the Extended Newick output.

test_that("bdr_net2newick writes hybrid nodes once in full and once as a reference", {
  # root -> X, Y;  X -> A, H;  Y -> H, C;  H -> B   (H is a hybridization node)
  net <- make_test_net(c(3, 2, 2, 0, 1, 0, 0),
                       c("root", "speciation", "speciation", "tip", "hybridization", "tip", "tip"),
                       rbind(c(1, 2), c(1, 3), c(2, 4), c(2, 5), c(5, 6), c(3, 5), c(3, 7)), 3,
                       labels = c("", "", "", "A", "", "B", "C"))
  expect_equal(bdr_net2newick(net), "((A:2,(B:1)#H1:1):1,(#H1:1,C:2):1);")
})

test_that("bdr_net2newick writes a plain tree as ordinary Newick", {
  net <- make_test_net(c(2, 1, 0, 0, 0), c("root", "speciation", "tip", "tip", "tip"),
                       rbind(c(1, 2), c(1, 3), c(2, 4), c(2, 5)), 2, labels = c("", "", "C", "A", "B"))
  expect_equal(bdr_net2newick(net), "((A:1,B:1):1,C:2);")
})

test_that("an introgression (a node with two parents and no child) is written with #LGT and a dummy leaf", {
  # both lineages continue: each has an attachment node with a branch of length zero to the introgression node
  net <- make_test_net(c(5, 2, 2, 2, 0, 0), c("root", "attachment", "attachment", "introgression", "tip", "tip"),
                       rbind(c(1, 2), c(1, 3), c(2, 5), c(2, 4), c(3, 6), c(3, 4)), 5,
                       labels = c("", "", "", "", "A", "B"))
  expect_equal(bdr_net2newick(net), "((A:2,(i1:0)#LGT1:0):3,(B:2,#LGT1:0):3);")
  skip_if_not_installed("ape")
  ev <- ape::read.evonet(text = bdr_net2newick(net))
  expect_equal(nrow(ev$reticulation), 1)
  expect_setequal(ev$tip.label, c("A", "B", "i1"))      # i1 only marks the event, it is not a species
})

test_that("a hybridization of two lineages that continue is written with branches of length zero", {
  net <- make_test_net(c(5, 2, 2, 2, 0, 0, 0), c("root", "attachment", "attachment", "hybridization", "tip", "tip", "tip"),
                       rbind(c(1, 2), c(1, 3), c(2, 5), c(2, 4), c(3, 6), c(3, 4), c(4, 7)), 5,
                       labels = c("", "", "", "", "A", "B", "H"))
  expect_equal(bdr_net2newick(net), "((A:2,(H:2)#H1:0):3,(B:2,#H1:0):3);")
})

test_that("simulated networks are structurally valid", {
  set.seed(11)
  for (i in 1:30) {
    pars <- c(runif(1, 0.3, 0.8), 10^runif(1, -0.5, 0.5), runif(1, 0.05, 0.3), runif(1, 0.05, 0.4),
              runif(1, 0.05, 0.5), runif(1, 0.05, 0.5), 40)
    sim <- bdr_sim(pars, age = 5)
    for (nm in c("tes", "tas")) {
      net <- sim[[nm]]; d <- net_degrees(net); ed <- net$edges
      isroot <- seq_len(d$n) == net$root
      expect_true(all(ed$length >= 0))                                  # branch lengths
      expect_true(all(d$indeg[!isroot] %in% 1:2))                       # one or two parents
      expect_false(any(d$indeg == 1 & d$outdeg == 1))                   # no degree-2 nodes left
      expect_equal(d$outdeg[net$root], 2)                               # crown: two root branches
      expect_true(all(d$outdeg[d$indeg == 2] %in% 0:1))                 # hybridization: one child; introgression: none
      expect_true(all(net$nodes$type[d$tip] %in% c("tip", "extinct")))
      expect_true(all(net$nodes$type[d$intro] == "introgression"))
      expect_true(all(net$nodes$type[d$hybrid] == "hybridization"))
      # a branch of length zero joins an attachment node to a reticulation node
      att <- net$nodes$type == "attachment"; zero <- ed$length < 1e-12
      expect_true(all(att[ed$from[zero]] & ed$reticulate[zero]))
      # an attachment node has one parent and two children: exactly one branch of length zero to a reticulation node,
      # and the lineage that continues (a branch of positive length: to a tip, a node, or, when the species
      # has no extant descendants after a later hybridization, directly into that hybridization node)
      expect_true(all(d$indeg[att] == 1)); expect_true(all(d$outdeg[att] == 2))
      expect_equal(as.vector(table(factor(ed$from[zero], levels = which(att)))), rep(1L, sum(att)))
      expect_true(all(ed$length[att[ed$from] & !zero] > 0))
      # an introgression node has two branches of length zero (an introgression with a ghost partner leaves no trace)
      for (v in which(d$intro)) expect_true(all(ed$length[ed$to == v] < 1e-12))
      # there are no subdivision nodes
      expect_false(any(net$nodes$type == "subdivision"))
    }
    expect_true(isTRUE(bdr_network_check(sim$tes)))
    # extant tips of tes are the extant species of L; tas has all species
    expect_equal(sum(sim$tes$nodes$type == "tip"), sum(sim$L$death_age == -1))
    expect_equal(sum(sim$tas$nodes$type %in% c("tip", "extinct")) >= sum(sim$tes$nodes$type == "tip"), TRUE)
    expect_equal(sum(sim$tes$nodes$type == "extinct"), 0)
  }
})

test_that("Extended Newick output can be read back by ape", {
  skip_if_not_installed("ape")
  set.seed(11)
  for (i in 1:30) {
    pars <- c(runif(1, 0.3, 0.8), 10^runif(1, -0.5, 0.5), runif(1, 0.05, 0.3), runif(1, 0.05, 0.4),
              runif(1, 0.05, 0.5), runif(1, 0.05, 0.5), 40)
    sim <- bdr_sim(pars, age = 5)
    for (nm in c("tes", "tas")) {
      net <- sim[[nm]]; d <- net_degrees(net); nwk <- sim[[paste0("newick_", nm)]]
      nret <- sum(d$indeg >= 2)
      labs <- regmatches(nwk, gregexpr("#(H|LGT)[0-9]+", nwk))[[1]]
      expect_equal(length(unique(labs)), nret)                          # one label per reticulation
      expect_true(all(table(labs) == 2))                                # defined once, referred to once
      ev <- if (nret == 0) ape::read.tree(text = nwk) else ape::read.evonet(text = nwk)
      # (ape reads a node whose children are all hybrid references as an unnamed tip;
      #  the dummy leaves i1, i2, ... mark the introgression nodes)
      expected <- c(net$nodes$label[d$tip], if (sum(d$intro)) paste0("i", seq_len(sum(d$intro))))
      expect_setequal(ev$tip.label[ev$tip.label != ""], expected)
      if (nret > 0) expect_equal(nrow(ev$reticulation), nret)
    }
  }
})

test_that("an introgression is observed only if both partners have extant descendants", {
  # root -> two lineages; both have an attachment node at age 2, with a branch of length zero to the
  # introgression node r; the lineages continue to the tips t1 and t2
  nodes <- function(t2type, t2age) data.frame(id = 1:6, age = c(5, 2, 2, 2, 0, t2age),
                      type = c("root", "attachment", "attachment", "introgression", "tip", t2type),
                      label = c("", "", "", "", "t1", "t2"), stringsAsFactors = FALSE)
  edges <- data.frame(from = c(1, 1, 2, 2, 3, 3), to = c(2, 3, 5, 4, 6, 4))
  # the partner has no extant descendant (its lineage goes extinct after the event): no trace in tes
  tes <- bdr_make_net(list(nodes = nodes("extinct", 1), edges = edges), 5, extant_only = TRUE)
  expect_equal(nrow(tes$nodes), 2)                                       # only root and the extant tip
  expect_equal(nrow(tes$reticulations), 0)
  # both partners have extant descendants: the introgression is kept, with two attachment nodes
  tes2 <- bdr_make_net(list(nodes = nodes("tip", 0), edges = edges), 5, extant_only = TRUE)
  expect_equal(tes2$reticulations$type, "introgression")
  expect_equal(nrow(tes2$nodes), 6)
  expect_equal(sum(tes2$nodes$type == "attachment"), 2)
  # in the network of all species the introgression is always there
  tas <- bdr_make_net(list(nodes = nodes("extinct", 1), edges = edges), 5, extant_only = FALSE)
  expect_equal(tas$reticulations$type, "introgression")
})

test_that("a host that leaves no descendants of its own becomes a ghost parent: a branch of positive length", {
  # lineage 1 continues (tip t1); lineage 2 goes extinct after the event; the hybrid h has a tip t3
  nodes <- function(t2type, t2age) data.frame(id = 1:7, age = c(5, 2, 2, 2, 0, t2age, 0),
                      type = c("root", "attachment", "attachment", "hybridization", "tip", t2type, "tip"),
                      label = c("", "", "", "", "t1", "t2", "t3"), stringsAsFactors = FALSE)
  edges <- data.frame(from = c(1, 1, 2, 2, 3, 3, 4), to = c(2, 3, 5, 4, 6, 4, 7))
  tes <- bdr_make_net(list(nodes = nodes("extinct", 1), edges = edges), 5, extant_only = TRUE)
  expect_equal(sum(tes$nodes$type == "attachment"), 1)                  # only the attachment of the host that continues
  expect_equal(nrow(tes$reticulations), 1)
  ie <- tes$edges[tes$edges$to == tes$reticulations$node, ]
  expect_equal(sort(ie$length), c(0, 5 - 2))                           # one branch of length zero, one ghost branch from the root
  expect_true(isTRUE(bdr_network_check(tes)))
  # the hybridization is also seen when both hosts continue
  tes2 <- bdr_make_net(list(nodes = nodes("tip", 0), edges = edges), 5, extant_only = TRUE)
  expect_equal(sum(tes2$nodes$type == "attachment"), 2)
  expect_equal(sort(tes2$edges$length[tes2$edges$to == tes2$reticulations$node]), c(0, 0))
})

test_that("bdr_sim checks its input", {
  expect_error(bdr_sim(c(0.5, 1, 0.1), age = 5))
  expect_error(bdr_sim(c(0.5, 1, 0.1, 0.1, 0.1, 0.1, -3), age = 5))
  expect_error(bdr_sim(c(0.5, 1, 0.1, 0.1, 0.1, 0.1, 30), age = -1))
  expect_error(bdr_sim(c(0.5, 1, 0.1, 0.1, 0.1, 0.1, 30), age = 5, soc = 3))
})

test_that("simulation from a stem works and the plot method runs", {
  set.seed(3)
  sim <- bdr_sim(c(0.5, 1, 0.1, 0.1, 0.1, 0.05, 30), age = 4, soc = 1)
  expect_s3_class(sim, "bdrsim")
  expect_equal(sum(sim$tes$edges$from == sim$tes$root), 1)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_silent(plot(sim))
  expect_silent(plot(sim, which = "tes"))
})

test_that("an introgression node is plotted halfway between its two parents, and attachments stay on their lineage", {
  net <- intro_pair_net(5, 2)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  xy <- plot(net)
  r <- 4; par <- c(2, 3)                                   # the introgression node and its two attachment nodes
  expect_equal(xy$y[r], mean(xy$y[par]))
  expect_equal(xy$x[r], -2)
  expect_equal(xy$y[2], xy$y[5]); expect_equal(xy$y[3], xy$y[6])   # an attachment is at the height of its lineage
  expect_equal(xy$x[2], -2)                                # at the age of the reticulation
  hyb <- plot(hyb_pair_net(5, 2))
  expect_equal(hyb$x[4], -2)
  expect_true(all(is.finite(hyb$y)))
})

# ---------------------------------------------------------------------------
# Tables of reticulations
# ---------------------------------------------------------------------------
test_that("the reticulation table of a network describes hybridizations and introgressions", {
  intro <- intro_pair_net(5, 2)$reticulations
  expect_equal(intro$type, "introgression")
  expect_equal(intro$age, 2)
  expect_setequal(c(intro$parent_1, intro$parent_2), c(2, 3))            # the two attachment nodes
  expect_true(is.na(intro$child))
  hyb <- hyb_pair_net(5, 2)$reticulations
  expect_equal(hyb$type, "hybridization")
  expect_equal(hyb$child_label, "t7")                                    # the hybrid species
  expect_equal(hyb$age, 2)
})

test_that("sim$reticulations agrees with the event log and with the networks", {
  set.seed(21)
  for (i in 1:60) {
    sim <- bdr_sim(c(0.6, 1, 0.2, 0.2, 0.3, 0.3, 40), age = 5)
    rt <- sim$reticulations
    expect_equal(sum(rt$type == "introgression"), sum(sim$events$event == "introgression"))
    expect_equal(sum(rt$type == "hybridization"), sum(sim$events$event == "hybridization"))
    expect_equal(sum(rt$in_tes), nrow(sim$tes$reticulations))            # each reticulation node is one event
    expect_equal(sum(rt$in_tas), nrow(sim$tas$reticulations))
    expect_true(all(rt$in_tas))
    expect_true(all(rt$in_tes <= rt$in_tas))
    expect_true(all(is.na(rt$hybrid[rt$type == "introgression"])))       # an introgression creates no species
    expect_true(all(!is.na(rt$hybrid[rt$type == "hybridization"])))
    # the two partners of an introgression are different species
    expect_true(all(rt$parent_1 != rt$parent_2))
    # the node types of the network agree with the table
    expect_equal(sum(sim$tes$reticulations$type == "introgression"), sum(rt$type == "introgression" & rt$in_tes))
  }
})
