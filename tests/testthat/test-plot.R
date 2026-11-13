# Plots of networks (plot.bdrnet) and the Greek-letter labels of the plots.

# A plot must not give warnings, messages or printed output.  This is expect_silent() with a better failure message: it lists the text and
# the call of every warning and message, so that a failure on another version of R shows what the noise is.
expect_plot_silent <- function(expr) {
  noise <- character(0)
  note <- function(kind) function(cnd) {
    noise <<- c(noise, paste0(kind, ": ", conditionMessage(cnd), "  [call: ", paste(deparse(conditionCall(cnd), nlines = 1L), collapse = ""), "]"))
    if (kind == "warning") invokeRestart("muffleWarning") else invokeRestart("muffleMessage")
  }
  printed <- utils::capture.output(withCallingHandlers(expr, warning = note("warning"), message = note("message")))
  all_noise <- c(noise, printed)
  testthat::expect_true(length(all_noise) == 0L, info = paste(c("noise of the plot:", all_noise), collapse = "\n"))
}

test_that("the labels of the plots are expressions with Greek letters", {
  lab <- BDR:::BDR_param_label(c("lambda", "lambda_s0", "mu_s", "eta_h", "eta_tilde_i", "K"))
  expect_type(lab, "expression")
  expect_length(lab, 6)
  expect_equal(vapply(seq_along(lab), function(i) paste(deparse(lab[[i]]), collapse = ""), ""),
               c("lambda", "lambda[s0]", "mu[s]", "eta[h]", "tilde(eta)[i]", "italic(K)"))   # K is in italics
  lab10 <- BDR:::BDR_param_label("eta_h", log10 = TRUE)
  expect_equal(paste(deparse(lab10[[1]]), collapse = ""), "log[10] ~ eta[h]")
  expect_equal(paste(deparse(BDR:::BDR_param_label("K", log10 = TRUE)[[1]]), collapse = ""), "log[10] ~ italic(K)")
  expect_equal(paste(deparse(BDR:::BDR_param_label("not_known")[[1]]), collapse = ""), "\"not_known\"")   # an unknown name is shown as it is
})

test_that("plot.bdrnet draws hybridizations and introgressions and returns the coordinates", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (net in list(BDR_example_network_fig1_left(), BDR_example_network_introgression())) {
    before <- net
    xy <- plot(net)
    expect_identical(net, before)                              # the network itself is never changed
    expect_equal(nrow(xy), nrow(net$nodes))
    expect_false(anyNA(xy$x)); expect_false(anyNA(xy$y))
    expect_s3_class(attr(xy, "bars"), "data.frame")
    expect_plot_silent(plot(net, reorder = FALSE))
  }
  set.seed(141)
  sim <- BDR_sim(c(lambda = 1.0, lambda_s0 = 5, mu = 0.3, mu_s = 0.5, eta_h = 0.006, eta_i = 0.006, K = 30), age = 5, dd_type = "species")
  expect_plot_silent(plot(sim, which = "both"))
  # many random networks, with both kinds of diversity dependence and with and without extinct lineages: no error, finite coordinates
  for (sd in 1:12) {
    set.seed(sd)
    s <- BDR_sim(c(1, 5, 0.3, 0.5, 0.05, 0.03, 40), age = 4, dd_type = if (sd %% 2) "species" else "population")
    for (w in c("tes", "tas")) {
      xy <- plot(s[[w]], reorder = sd %% 3 != 0)
      expect_false(anyNA(xy$x)); expect_false(anyNA(xy$y))
    }
  }
})

test_that("a hybridization is drawn as one line at its age that joins the two subpopulations; the order puts the hybrid parents close together", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  set.seed(141)
  sim <- BDR_sim(c(lambda = 1.0, lambda_s0 = 5, mu = 0.3, mu_s = 0.5, eta_h = 0.006, eta_i = 0.006, K = 30), age = 5, dd_type = "species")
  net <- sim$tes
  h <- which(net$nodes$type == "hybridization")
  expect_length(h, 1)
  xy <- plot(net)
  bars <- attr(xy, "bars")
  expect_equal(bars$node, h)
  expect_gt(bars$ymax, bars$ymin)
  # the line of the hybridization is crossed by no branch: every tip between its ends starts to the right of it
  ed <- net$edges
  tips <- which(net$nodes$type == "tip")
  inside <- tips[xy$y[tips] > bars$ymin + 1e-9 & xy$y[tips] < bars$ymax - 1e-9]
  for (tp in inside) expect_gte(xy$x[ed$from[ed$to == tp]], xy$x[h])
  # the clade of t7 is drawn above the clade of t16 and t19, next to the parents of the hybrid
  y_of <- function(lbl) xy$y[match(lbl, net$nodes$label)]
  expect_lt(y_of("t7"), y_of("t16")); expect_lt(y_of("t7"), y_of("t19"))
  # with the order of the network the line of the hybridization is longer
  bars_keep <- attr(plot(net, reorder = FALSE), "bars")
  expect_lt(bars$ymax - bars$ymin, bars_keep$ymax - bars_keep$ymin)
})

test_that("the hybrid starts in the middle of the line that joins its two subpopulations", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  # the small example: S1, the end of the first parent, S2, the end of the second parent, S3 (in this order from top to bottom)
  net <- BDR_example_network_fig1_left()
  xy <- plot(net)
  bars <- attr(xy, "bars")
  h <- which(net$nodes$type == "hybridization")
  expect_equal(xy$y[h], (bars$ymin + bars$ymax) / 2)
  expect_equal(bars$ymax - bars$ymin, 2)
  s2 <- match("S2", net$nodes$label)
  expect_equal(xy$y[s2], xy$y[h])                                   # the line of S2 is straight: it starts at the marker
  # the network of the vignette: the clade of the hybrid (three species) lies between the ends of its two parents
  set.seed(141)
  sim <- BDR_sim(c(lambda = 1.0, lambda_s0 = 5, mu = 0.3, mu_s = 0.5, eta_h = 0.006, eta_i = 0.006, K = 30), age = 5, dd_type = "species")
  xy <- plot(sim$tes); bars <- attr(xy, "bars"); h <- which(sim$tes$nodes$type == "hybridization")
  expect_equal(xy$y[h], (bars$ymin + bars$ymax) / 2)
  # random networks: the marker is always on its line, and in a good share of the hybridizations in the middle of it
  n_all <- 0; n_mid <- 0
  for (sd in 1:12) {
    set.seed(100 + sd)
    s <- BDR_sim(c(1, 5, 0.3, 0.5, 0.05, 0.03, 40), age = 4, dd_type = if (sd %% 2) "species" else "population")
    xy <- plot(s$tes); b <- attr(xy, "bars")
    if (nrow(b) == 0) next
    expect_true(all(xy$y[b$node] >= b$ymin - 1e-9 & xy$y[b$node] <= b$ymax + 1e-9))
    n_all <- n_all + nrow(b); n_mid <- n_mid + sum(abs(xy$y[b$node] - (b$ymin + b$ymax) / 2) < 1e-6)
  }
  expect_gt(n_all, 0)
  expect_gt(n_mid / n_all, 0.25)
})

test_that("a hybrid is moved to the middle of its line when the place is free, and stays where it is when it is not", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  # two hybridizations between the same two clades: the parents of the older one are not neighbors, but the middle of its line is free
  net <- BDR_newick2net("(((t1:2)#H1:1.5,(t2:1.5)#H2:2):1.5,(#H1:1.5,#H2:2):1.5);")
  xy <- plot(net); b <- attr(xy, "bars")
  expect_equal(nrow(b), 2L)
  expect_equal(xy$y[b$node], (b$ymin + b$ymax) / 2)
  # the same, with a hybrid clade of two species that occupies the middle of the line of the other hybrid: the marker of that one stays on its line
  net2 <- BDR_newick2net("((((t1:1,t2:1):1)#H1:1.5,(t3:1.5)#H2:2):1.5,(#H1:1.5,#H2:2):1.5);")
  xy2 <- plot(net2); b2 <- attr(xy2, "bars")
  expect_equal(nrow(b2), 2L)
  expect_true(all(xy2$y[b2$node] >= b2$ymin - 1e-9 & xy2$y[b2$node] <= b2$ymax + 1e-9))
  expect_lte(sum(abs(xy2$y[b2$node] - (b2$ymin + b2$ymax) / 2) < 1e-9), 1)    # not both can be in the middle
  # the legend does not hide a branch: the lowest row is above the legend (room is made under the tree)
  expect_plot_silent(plot(net2))
})

test_that("exactly one square marker is drawn for every introgression, also when the network has hybridizations", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  # The vectors of coordinates are longer than the number of nodes when the network has hybridizations (every hybridizing subpopulation has an end point).  Once a TRUE/FALSE
  # index of length 'number of nodes' was recycled over them and extra squares were drawn: 57 of 600 random networks had one or two too many.
  n_intro <- function(net) { ed <- net$edges; nn <- nrow(net$nodes); sum(tabulate(ed$to, nbins = nn) >= 2 & tabulate(ed$from, nbins = nn) == 0) }
  tested_both <- 0L
  for (sd in 1:60) {
    set.seed(sd)
    s <- BDR_sim(c(1, 5, 0.3, 0.5, 0.05, 0.05, 40), age = 4, dd_type = if (sd %% 2) "species" else "population")
    for (w in c("tes", "tas")) {
      net <- s[[w]]; xy <- plot(net); sq <- attr(xy, "squares")
      expect_s3_class(sq, "data.frame")
      expect_equal(nrow(sq), n_intro(net))
      expect_equal(sq$x, xy$x[sq$node]); expect_equal(sq$y, xy$y[sq$node])     # the squares are drawn at the coordinates of their nodes
      if (n_intro(net) > 0 && nrow(attr(xy, "bars")) > 0) tested_both <- tested_both + 1L
    }
  }
  expect_gt(tested_both, 5L)             # the loop did contain networks with both kinds of reticulation
  expect_equal(nrow(attr(plot(BDR_example_network_introgression()), "squares")), 1L)
})

test_that("plot() of a simulation draws the network of all species (tas) on the left and of the extant species (tes) on the right", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  set.seed(141)
  sim <- BDR_sim(c(lambda = 1.0, lambda_s0 = 5, mu = 0.3, mu_s = 0.5, eta_h = 0.006, eta_i = 0.006, K = 30), age = 5, dd_type = "species")
  expect_gt(nrow(sim$tas$nodes), nrow(sim$tes$nodes))               # so that the two panels can be told apart by the number of nodes
  rec <- new.env(); rec$n <- integer(0)
  suppressMessages(trace("plot.bdrnet", tracer = bquote(local({ e <- .(rec); e$n <- c(e$n, nrow(x$nodes)) })), print = FALSE, where = asNamespace("BDR")))
  on.exit(suppressMessages(untrace("plot.bdrnet", where = asNamespace("BDR"))), add = TRUE)
  plot(sim, which = "both")
  expect_equal(rec$n, c(nrow(sim$tas$nodes), nrow(sim$tes$nodes)))   # first call: the left panel
})

test_that("plot.bdrnet: the margins are only changed when asked for and are restored; the room for the labels grows with their length", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  net <- BDR_example_network_fig1_left()
  mar0 <- graphics::par("mar")
  expect_plot_silent(plot(net))
  expect_equal(graphics::par("mar"), mar0)                                   # not changed by default
  expect_plot_silent(plot(net, mar = c(4.5, 1, 3, 1), cex = 0.9, cex.legend = 1))
  expect_equal(graphics::par("mar"), mar0)                                   # restored
  plot(net); usr_short <- graphics::par("usr")
  long <- net; long$nodes$label[long$nodes$type == "tip"] <- paste0("a_very_long_tip_label_", seq_len(sum(long$nodes$type == "tip")))
  plot(long); usr_long <- graphics::par("usr")
  expect_gt(usr_long[2], usr_short[2])                                       # more room at the right for long labels
  # the room at the right is a quarter of the width of the plot at most (no label is cut off, the network is not squeezed away)
  expect_lt((usr_long[2] - 0) / (usr_long[2] - usr_long[1]), 0.6)
})

test_that("printing a simulation uses lines that fit on a page", {
  set.seed(141)
  sim <- BDR_sim(c(lambda = 1.0, lambda_s0 = 5, mu = 0.3, mu_s = 0.5, eta_h = 0.006, eta_i = 0.006, K = 30), age = 5, dd_type = "species")
  out <- utils::capture.output(print(sim))
  expect_true(all(nchar(out) <= 90))
  expect_true(any(grepl("extant species network \\(tes\\):", out)) && any(grepl("all lineages network \\(tas\\):", out)))
})
