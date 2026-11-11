# bdr_plot.R
#
# Base-graphics plots of phylogenetic networks.
#
# Layout: time before present on the x-axis (root at the left, present at the
# right).  Tips are spread on the y-axis in depth-first order.
#  * A hybridization node (two parents, one child) is placed under ONE of its
#    two parents; its other incoming branch is drawn as an elbow towards it.
#    Which parent that is, is ARBITRARY and has no meaning: it alternates with
#    the number of the node.  A reticulation has no direction.
#  * An introgression node (two parents, no child) has no tip below it; it is
#    placed halfway between its two parents on the y-axis and both incoming
#    branches are drawn as elbows towards it.
#  * An attachment node (the point where a lineage takes part in an introgression) is
#    drawn at the height of the lineage that continues, so that the lineage stays straight; its
#    branch of length zero to the introgression node is a vertical line at the age of the introgression.
# Branches into a hybridization node are solid red, branches into an introgression
# node are dashed red.

#' Plot a phylogenetic network
#'
#' @param x A network of class \code{bdrnet} (e.g. \code{sim$tes} or
#'   \code{sim$tas}).
#' @param show.tip.label Show tip labels.
#' @param col.tree Color of ordinary branches.
#' @param col.retic Color of branches entering a reticulation node.
#' @param col.extinct Color of extinct and unsampled tips and their labels.
#' @param cex Text size of the tip labels.
#' @param main Plot title.
#' @param ... Not used.
#' @details A hybridization (a node with two parents and one child, the hybrid species) is
#'   drawn with solid red branches and a round marker. An introgression (two parents, no
#'   child, no new species) is drawn with dashed red branches and a square marker halfway
#'   between its parents. Reticulations have no direction. The branch of length zero from the
#'   lineage that takes part in an introgression (an attachment node) to the introgression node is a
#'   vertical line at the age of the introgression; the lineage itself stays straight.
#' @return Invisibly, a data frame with the plot coordinates of the nodes.
#' @author Rampal S. Etienne & Bart Haegeman
#' @export
plot.bdrnet <- function(x, show.tip.label = TRUE, col.tree = "black",
                        col.retic = "red3", col.extinct = "gray45",
                        cex = 0.8, main = "", ...) {
  nodes <- x$nodes; ed <- x$edges; nn <- nrow(nodes)
  indeg <- tabulate(ed$to, nbins = nn); outdeg <- tabulate(ed$from, nbins = nn)
  isintro <- indeg >= 2 & outdeg == 0
  isatt <- nodes$type == "attachment"
  kids_e <- split(seq_len(nrow(ed)), factor(ed$from, levels = seq_len(nn)))
  tree_edge <- BDR_plot_tree_edge(net = x)
  tree_kids <- lapply(seq_len(nn), function(v) {
    ke <- kids_e[[v]]; ke <- ke[tree_edge[ed$to[ke]] == ke]; ch <- ed$to[ke]; ch[!isintro[ch]]
  })
  ypos <- rep(NA_real_, nn); counter <- 0
  place <- function(v) {
    ch <- tree_kids[[v]]
    if (length(ch) == 0) { counter <<- counter + 1; ypos[v] <<- counter; return(invisible()) }
    for (u in ch) place(u)
    ypos[v] <<- mean(ypos[ch])
    if (isatt[v]) {                       # an attachment stays at the height of the lineage that continues
      cont <- ch[ed$length[tree_edge[ch]] > 0]
      if (length(cont) == 1) ypos[v] <<- ypos[cont]
    }
  }
  place(x$root)
  for (v in which(isintro)) ypos[v] <- mean(ypos[ed$from[ed$to == v]])
  xpos <- -nodes$age
  ntip <- counter

  xr <- c(-x$age, 0); pad <- 0.14 * x$age
  graphics::plot.new()
  graphics::plot.window(xlim = c(xr[1] - 0.03 * x$age, xr[2] + (if (show.tip.label) pad else 0.03 * x$age)),
                        ylim = c(ntip + 0.5, 0.5))
  graphics::axis(1, at = pretty(c(0, x$age)) * -1, labels = pretty(c(0, x$age)))
  graphics::title(main = main, xlab = "Time before present")

  draw_edge <- function(e, col, lty = 1) {
    f <- ed$from[e]; v <- ed$to[e]
    graphics::segments(xpos[f], ypos[f], xpos[f], ypos[v], col = col, lwd = 1.4, lty = lty)
    graphics::segments(xpos[f], ypos[v], xpos[v], ypos[v], col = col, lwd = 1.4, lty = lty)
  }
  into_intro <- isintro[ed$to]
  for (e in which(!ed$reticulate)) draw_edge(e, col.tree)
  for (e in which(ed$reticulate & !into_intro)) draw_edge(e, col.retic)
  for (e in which(into_intro)) draw_edge(e, col.retic, lty = 2)

  hyb <- indeg >= 2 & !isintro
  graphics::points(xpos[hyb], ypos[hyb], pch = 16, col = col.retic, cex = 0.9)
  graphics::points(xpos[isintro], ypos[isintro], pch = 15, col = col.retic, cex = 0.9)
  tips <- which(nodes$type %in% c("tip", "extinct", "unsampled"))
  ext <- nodes$type[tips] != "tip"
  graphics::points(xpos[tips][ext], ypos[tips][ext], pch = 4, col = col.extinct, cex = 0.9)
  if (show.tip.label) {
    graphics::text(xpos[tips] + 0.012 * x$age, ypos[tips], nodes$label[tips], adj = 0, cex = cex,
                   col = ifelse(ext, col.extinct, "black"))
  }
  if (any(hyb) || any(isintro)) {
    leg <- c(if (any(hyb)) "hybridization (round)", if (any(isintro)) "introgression (square, dashed)")
    graphics::legend("bottomleft", legend = leg, lty = c(if (any(hyb)) 1, if (any(isintro)) 2),
                     pch = c(if (any(hyb)) 16, if (any(isintro)) 15), col = col.retic, bty = "n", cex = 0.7)
  }
  invisible(data.frame(id = nodes$id, x = xpos, y = ypos))
}

#' Plot the networks of a simulation
#'
#' Plots the network of the extant species (\code{tes}) and of all species
#' including extinct ones (\code{tas}) side by side.
#'
#' @param x A \code{bdrsim} object from \code{\link{BDR_sim}}.
#' @param which \code{"both"} (default), \code{"tes"} (extant species only) or
#'   \code{"tas"} (all species, extinct ones marked with a cross).
#' @param ... Passed on to \code{\link{plot.bdrnet}}.
#' @author Rampal S. Etienne & Bart Haegeman
#' @export
plot.bdrsim <- function(x, which = c("both", "tes", "tas"), ...) {
  which <- match.arg(which)
  if (which == "both") {
    op <- graphics::par(mfrow = c(1, 2)); on.exit(graphics::par(op))
    plot(x$tes, main = "Extant species only (tes)", ...)
    plot(x$tas, main = "All species, extinct marked x (tas)", ...)
  } else if (which == "tes") {
    plot(x$tes, main = "Extant species only (tes)", ...)
  } else {
    plot(x$tas, main = "All species, extinct marked x (tas)", ...)
  }
  invisible(x)
}

# The incoming branch under which each node is placed in the plot (NA for the root).
# For a reticulation node the choice alternates with the node number: it is
# arbitrary on purpose, because a reticulation has no direction.
BDR_plot_tree_edge <- function(net) {
  ed <- net$edges; nn <- nrow(net$nodes)
  tree_edge <- rep(NA_integer_, nn)
  for (v in seq_len(nn)) {
    ie <- which(ed$to == v)
    if (length(ie) == 1) tree_edge[v] <- ie
    if (length(ie) >= 2) tree_edge[v] <- ie[if (v %% 2 == 0) 2 else 1]
  }
  tree_edge
}
