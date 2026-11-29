# bdr_plot.R
#
# Base-graphics plots of phylogenetic networks.
#
# Layout: time before present on the x-axis (root at the left, present at the
# right).  Tips are spread on the y-axis in depth-first order.
#  * Every branch follows its normal route: it leaves its subdivision (or other node) as an ordinary branch with a
#    slot of its own, next to its sister branch, and runs straight on.  This holds also for the two subpopulations
#    that hybridize: each of them has a slot of its own and runs to the age of the hybridization.
#  * A hybridization is drawn only where it happens, at the age of the hybridization: a vertical line in the
#    reticulation color joins the ends of the two subpopulations that hybridize, and the new species starts from the round marker in the
#    middle of that line.  The clade of the hybrid is placed right behind the end of the subpopulation that comes first in the drawing,
#    so that it lies between the ends of the two subpopulations when these are neighbors; which subpopulation comes first has no meaning.
#    A reticulation has no direction.
#  * An introgression node (two parents, no child) has no tip below it; it is
#    placed halfway between its two parents on the y-axis and both incoming
#    branches are drawn as elbows towards it.
#  * An attachment node (the point where a lineage takes part in an introgression) is
#    drawn at the height of the lineage that continues, so that the lineage stays straight; its
#    branch of length zero to the introgression node is a vertical line at the age of the introgression.
#  * The order of the branches that leave a node is chosen so that the reticulation lines are short and are crossed by few branches (see 'reorder'); it has no meaning either.
# Branches into an introgression node are dashed in the reticulation color.
#  * A cross marks an EXTINCTION: the end of a lineage before the present (a node of type "extinct").  It is drawn in the color of
#    the branches with a thick line (since 1.0.16; before, the cross was gray, and the end of an unsampled subpopulation at the
#    present had a cross too).  The legend has one entry for the cross.  The labels that BDR_sim() gives:
#      t<number>  the species with that number: a tip at the present if the species is extant; a cross where the species went extinct
#                 (the extinction of a species with two subpopulations ends both at the same moment: two crosses with the same label)
#      x<number>  the subpopulation with that number, which went extinct while its species lives on (the event "loss of a
#                 subpopulation"): a cross
#      u<number>  the subpopulation with that number of an EXTANT species with two subpopulations that is not the sampled one: it
#                 ends at the present, without a cross (it is alive); its label has the color col.extinct, as the labels at the crosses

# What ends at every cross: "extinct species", or "lost subpopulation" for a label x<number> (the label that the simulator gives to
# the end of a subpopulation that goes extinct while its species lives on)
BDR_plot_end_kind <- function(label) ifelse(grepl("^x[0-9]+$", label), "lost subpopulation", "extinct species")

# How a cross is drawn (also in the legend): the plotting symbol, its size and the width of its lines (the branches have width 1.4)
BDR_plot_cross_style <- list(pch = 4, cex = 0.9, lwd = 2)

# Draw the crosses (a function of its own, so that the tests can see what is drawn)
BDR_plot_draw_crosses <- function(x, y, col) {
  st <- BDR_plot_cross_style
  graphics::points(x, y, pch = st$pch, col = col, cex = st$cex, lwd = st$lwd)
}

#' Plot a phylogenetic network
#'
#' @param x A network of class \code{bdrnet} (e.g. \code{sim$tes} or
#'   \code{sim$tas}).
#' @param show.tip.label Show tip labels.
#' @param col.tree Color of ordinary branches (also of the two subpopulations that hybridize).
#' @param col.retic Color of the line that joins the two subpopulations that hybridize, of the marker, and of the branches of an introgression.
#' @param col.extinct Color of the labels of the ends that are not sampled tips: the extinctions (crosses), the unsampled
#'   subpopulations of extant species, and the extant species that are not in the sample (\code{BDR_sim} with \code{sampling_fraction} below 1). The cross itself has the color of the branches (\code{col.tree}) since version 1.0.16.
#' @param cex Text size of the tip labels.
#' @param cex.legend Text size of the legend.
#' @param mar The margins of the plot in lines, as in \code{par("mar")}. The default \code{NULL} keeps the current margins of the
#'   device. A network plot has no vertical axis, so the margins at the left and the right can be small, for example
#'   \code{mar = c(4.5, 1, 3, 1)}, which leaves more room for the network; the margins are restored afterwards.
#' @param main Plot title.
#' @param reorder Choose the order of the branches that leave a node so that the lines of the hybridizations
#'   are short and are crossed by few branches (\code{TRUE}, the default), or keep the order of the network (\code{FALSE}). Only the
#'   order in the drawing changes, not the network. For very large networks the order is not optimized.
#' @param ... Not used.
#' @details Every branch is drawn along its normal route: it leaves its subdivision as an ordinary black branch next
#'   to its sister and runs straight on. A hybridization (a node with two parents and one child, the hybrid species) is
#'   drawn only at the age of the hybridization: the two subpopulations that hybridize run to that age, and a vertical line in the
#'   reticulation color (\code{col.retic}) joins them there. A round marker sits on that line, where the hybrid species starts; the clade of the hybrid
#'   is drawn between the ends of the two subpopulations when these are neighbors in the drawing (\code{plot()} tries to make them so), and then the marker is exactly in the
#'   middle of the line. An
#'   introgression (two parents, no child, no new species) is drawn with dashed branches in the reticulation color and a square marker halfway
#'   between its parents. Reticulations have no direction. The branch of length zero from the
#'   lineage that takes part in an introgression (an attachment node) to the introgression node is a
#'   vertical line at the age of the introgression; the lineage itself stays straight.
#'
#'   \strong{Crosses and labels.} A cross marks an extinction: the end of a lineage before the present. It is drawn with a thick
#'   line in the color of the branches, and the legend has one entry for it. In the networks of \code{\link{BDR_sim}} (the element
#'   \code{tas}) every label is a letter and a number. \code{t} is followed by the number of a species: at the present it is the tip
#'   of an extant species, and at a cross it is the extinction of that species. The extinction of a species with two subpopulations
#'   ends both subpopulations at the same moment, so it has two crosses with the same label. \code{x} is followed by the number of a
#'   subpopulation that went extinct while its species lives on (the event with rate \code{mu_s}); it ends in a cross.
#'   \code{u} is followed by the number of a subpopulation of an extant species with two subpopulations that is not the sampled
#'   one. It is alive, so it ends at the present without a cross; its label has the color \code{col.extinct}, like the labels at
#'   the crosses, to tell it from the sampled tips. \code{m} is followed by the number of an extant species that is not in the sample
#'   (only in simulations with \code{sampling_fraction} below 1); it also ends at the present without a cross, with a label in the
#'   color \code{col.extinct}.
#' @return Invisibly, a data frame with the plot coordinates of the nodes. The attribute \code{"bars"} is a data frame with the lowest and
#'   highest position of the reticulation line of every hybridization. The attribute \code{"squares"} is a data frame with the node number and the
#'   position of the square marker of every introgression. The attribute \code{"crosses"} is a data frame with the node number, the position and
#'   the kind (\code{"extinct species"} or \code{"lost subpopulation"}) of every cross, and the attribute \code{"legend"} holds the entries of the legend.
#' @author Rampal S. Etienne & Bart Haegeman
#' @export
plot.bdrnet <- function(x, show.tip.label = TRUE, col.tree = "black",
                        col.retic = "red3", col.extinct = "gray45",
                        cex = 0.8, main = "", reorder = TRUE, cex.legend = 0.85, mar = NULL, ...) {
  if (!is.null(mar)) { op_mar <- graphics::par(mar = mar); on.exit(graphics::par(op_mar), add = TRUE) }
  nodes <- x$nodes; ed <- x$edges; nn <- nrow(nodes); ne <- nrow(ed)
  indeg <- tabulate(ed$to, nbins = nn); outdeg <- tabulate(ed$from, nbins = nn)
  isintro <- indeg >= 2 & outdeg == 0
  isatt <- nodes$type == "attachment"
  hyb <- indeg >= 2 & !isintro
  kids_e <- split(seq_len(ne), factor(ed$from, levels = seq_len(nn)))
  tree_edge <- BDR_plot_tree_edge(net = x)

  # Every branch that enters a hybridization node ends in a point of its own (an "end point", numbered nn + 1, ...): the end of the
  # subpopulation that hybridizes. It has a slot in the plot like a tip, so that the subpopulation runs straight on.
  into_hyb <- which(hyb[ed$to])
  virt <- integer(ne); virt[into_hyb] <- nn + seq_along(into_hyb)
  nall <- nn + length(into_hyb)
  edge_in <- c(tree_edge, into_hyb)                 # the branch that enters each node (and each end point)
  # What is drawn after each node, in order from top to bottom: its branches (the end points of the subpopulations that hybridize
  # included). An introgression node has no slot. The clade of a hybrid is not a branch of a node: it is placed behind the end point of
  # the two subpopulations that is reached first (see 'layout_y').
  lk <- lapply(seq_len(nn), function(v) {
    out <- integer(0)
    for (e in kids_e[[v]]) {
      u <- ed$to[e]
      if (isintro[u]) next
      out <- c(out, if (hyb[u]) virt[e] else u)
    }
    out
  })
  end_hyb <- integer(nall); end_hyb[virt[into_hyb]] <- ed$to[into_hyb]      # the hybridization node at which an end point lies

  # y positions of the nodes for a given order (lk); tips and end points are spread in depth-first order. When the first of the two end points
  # of a hybridization is reached, the clade of the hybrid is placed right behind it. 'trail' is the order in which the nodes get their
  # position, and the nodes of the clade of hybrid h are trail[(i0[h] + 1):i1[h]].
  layout_y <- function(lk) {
    y <- rep(NA_real_, nall); counter <- 0
    trail <- integer(nall); nt <- 0; i0 <- integer(nn); i1 <- integer(nn); placed <- logical(nn)
    place <- function(v) {
      ch <- if (v <= nn) lk[[v]] else integer(0)
      if (length(ch) == 0) {
        counter <<- counter + 1; y[v] <<- counter; nt <<- nt + 1; trail[nt] <<- v
        if (v > nn) {                       # the end of a subpopulation that hybridizes: the hybrid follows, if it is not placed yet
          h <- end_hyb[v]
          if (!placed[h]) {
            placed[h] <<- TRUE; i0[h] <<- nt
            place(h)
            i1[h] <<- nt
          }
        }
        return(invisible())
      }
      for (u in ch) place(u)
      y[v] <<- mean(y[ch])
      if (isatt[v]) {                       # an attachment stays at the height of the lineage that continues
        cont <- ch[ed$length[edge_in[ch]] > 0]
        if (length(cont) == 1) y[v] <<- y[cont]
      }
      nt <<- nt + 1; trail[nt] <<- v
    }
    place(x$root)
    for (v in which(isintro)) y[v] <- mean(y[ed$from[ed$to == v]])
    list(y = y, ntip = counter, trail = trail, i0 = i0, i1 = i1)
  }

  # Order of the branches: try every order of the branches that leave a node and keep the best one. The cost is, for every hybridization,
  # the length of its reticulation line plus the number of branches that cross that line plus (with a weight of 0.3) the distance of the hybrid
  # to the middle of that line, and, with a small weight, the distance between the two lineages of an introgression. Only the ancestors of reticulations are tried, and only strict improvements are accepted.
  hyb_nodes <- which(hyb)
  hyb_ends  <- lapply(hyb_nodes, function(h) c(h, virt[which(ed$to == h)]))
  intro_par <- lapply(which(isintro), function(v) ed$from[ed$to == v])
  if (reorder && (length(hyb_ends) + length(intro_par)) > 0) {
    end_of <- ifelse(virt > 0, virt, ed$to)                      # the node (or end point) at which each branch ends
    xf <- -nodes$age[ed$from]; xt <- -nodes$age[ed$to]           # the age of an end point is the age of its hybridization = that of ed$to
    xh <- -nodes$age[hyb_nodes]
    cost <- function(y) {
      ch <- 0; ci <- 0; yt <- y[end_of]
      for (k in seq_along(hyb_ends)) {
        r <- range(y[hyb_ends[[k]]])
        ym <- mean(y[hyb_ends[[k]][-1]])
        ch <- ch + (r[2] - r[1]) + sum(xf < xh[k] & xt > xh[k] & yt > r[1] + 1e-9 & yt < r[2] - 1e-9) + 0.3 * abs(y[hyb_ends[[k]][1]] - ym)
      }
      for (a in intro_par) ci <- ci + abs(y[a[1]] - y[a[2]])
      ch + 0.05 * ci
    }
    up <- function(v) { out <- integer(0); while (!is.na(tree_edge[v])) { v <- ed$from[tree_edge[v]]; out <- c(out, v) }; out }
    ret_nodes <- c(unlist(lapply(hyb_nodes, function(h) c(h, ed$from[ed$to == h]))), unlist(intro_par))
    cand <- sort(unique(unlist(lapply(ret_nodes, function(v) c(v, up(v))))))
    cand <- cand[lengths(lk[cand]) >= 2 & lengths(lk[cand]) <= 4]
    all_perms <- function(v) { if (length(v) <= 1) return(list(v)); out <- list(); for (i in seq_along(v)) for (p in all_perms(v[-i])) out[[length(out) + 1]] <- c(v[i], p); out }
    if (length(cand) > 0 && length(cand) * nall <= 5e4) {
      search <- function(lk) {                    # improve one starting order; only strict improvements are accepted
        best <- cost(layout_y(lk)$y)
        for (sweep in 1:4) {
          improved <- FALSE
          for (v in cand) {
            cur <- lk[[v]]; keep <- cur
            for (pm in all_perms(seq_along(cur))) {
              lk[[v]] <- cur[pm]
              cst <- cost(layout_y(lk)$y)
              if (cst < best - 1e-9) { best <- cst; keep <- cur[pm]; improved <- TRUE }
            }
            lk[[v]] <- keep
          }
          if (!improved) break
        }
        if (length(cand) >= 2 && length(cand) * nall <= 2000) {        # small networks: also change the order at two nodes at the same time
          for (round in 1:2) {
            improved <- FALSE
            for (i1 in seq_len(length(cand) - 1)) for (i2 in (i1 + 1):length(cand)) {
              v <- cand[i1]; w <- cand[i2]; cv <- lk[[v]]; cw <- lk[[w]]
              pv <- all_perms(seq_along(cv)); pw <- all_perms(seq_along(cw))
              if (length(pv) * length(pw) > 150) next
              keep_v <- cv; keep_w <- cw
              for (a1 in pv) for (a2 in pw) {
                lk[[v]] <- cv[a1]; lk[[w]] <- cw[a2]
                cst <- cost(layout_y(lk)$y)
                if (cst < best - 1e-9) { best <- cst; keep_v <- cv[a1]; keep_w <- cw[a2]; improved <- TRUE }
              }
              lk[[v]] <- keep_v; lk[[w]] <- keep_w
            }
            if (!improved) break
          }
        }
        list(lk = lk, cost = best)
      }
      starts <- list(lk)                          # for small networks two more starting orders are tried (no random numbers are used)
      if (length(cand) * nall <= 5000) {
        lk_rev <- lk; lk_rot <- lk
        for (v in cand) { lk_rev[[v]] <- rev(lk[[v]]); lk_rot[[v]] <- lk[[v]][c(seq_along(lk[[v]])[-1], 1)] }
        starts <- c(starts, list(lk_rev, lk_rot))
      }
      sols <- lapply(starts, search)
      lk <- sols[[which.min(vapply(sols, function(z) z$cost, numeric(1)))]]$lk
    }
  }
  lay <- layout_y(lk); y <- lay$y; ntip <- lay$ntip
  xpos <- c(-nodes$age, -nodes$age[ed$to[into_hyb]])      # an end point has the age of its hybridization
  # The hybrid starts in the middle of the line that joins the ends of its two subpopulations. When the clade of the hybrid lies exactly
  # between these two ends (they are neighbors in the drawing), the whole clade is moved up or down by the small amount that is needed
  # (less than 1.5 rows). A clade that contains the ends of other hybridizations is moved with them, so a few rounds are made. When
  # the two ends are not neighbors, the clade is moved to the middle of the line if the place there is free (no other branch or line
  # runs through the rows that it would occupy, to the right of the line); otherwise it stays where it is.
  fix_intro <- function() for (v in which(isintro)) y[v] <<- mean(y[ed$from[ed$to == v]])
  into_intro_edge <- function(ed, isintro) isintro[ed$to]
  if (length(hyb_nodes) > 0) {
    slot <- y; is_leaf <- function(v) v > nn || length(lk[[v]]) == 0
    clade <- lapply(hyb_nodes, function(h) lay$trail[(lay$i0[h] + 1):lay$i1[h]])
    between <- vapply(seq_along(hyb_nodes), function(k) {
      e2 <- hyb_ends[[k]][-1]; kk <- sum(vapply(clade[[k]], is_leaf, logical(1)))
      abs(slot[e2[1]] - slot[e2[2]]) == kk + 1
    }, logical(1))
    for (round in 1:3) for (k in which(between)) {
      d <- mean(y[hyb_ends[[k]][-1]]) - y[hyb_nodes[k]]
      if (abs(d) > 1e-9 && abs(d) < 1.5) y[clade[[k]]] <- y[clade[[k]]] + d
    }
    fix_intro()
    v_end <- ifelse(virt > 0, virt, ed$to)                      # the node (or end point) at which each branch ends
    for (k in seq_along(hyb_nodes)) {
      h <- hyb_nodes[k]; mem <- clade[[k]]; d <- mean(y[hyb_ends[[k]][-1]]) - y[h]
      if (abs(d) < 1e-9 || any(mem > nn) || any(isatt[mem])) next      # not for a clade that contains the ends of other hybridizations or attachments
      yr <- range(y[mem]) + d
      if (yr[1] < 0.75 || yr[2] > ntip + 0.25) next
      oth <- !(v_end %in% mem)                                  # the branches that do not belong to the clade
      xe <- xpos[v_end]; xf <- xpos[ed$from]; ye <- y[v_end]; yf <- y[ed$from]
      xe <- xe + ifelse(v_end <= nn & nodes$type[pmin(v_end, nn)] %in% c("tip", "extinct", "unsampled", "missing"), (if (show.tip.label) 0.14 else 0.02) * x$age, 0)   # the label of a tip is part of its line
      blocked <- any(oth & xe > xpos[h] + 1e-9 & ye > yr[1] - 0.45 & ye < yr[2] + 0.45) |
                 any(oth & xf > xpos[h] + 1e-9 & pmax(ye, yf) > yr[1] - 0.25 & pmin(ye, yf) < yr[2] + 0.25)
      for (j in setdiff(seq_along(hyb_nodes), k)) {
        yy <- y[hyb_ends[[j]]]
        if (xpos[hyb_nodes[j]] > xpos[h] + 1e-9 && max(yy) > yr[1] - 0.25 && min(yy) < yr[2] + 0.25) blocked <- TRUE
      }
      if (!blocked) y[mem] <- y[mem] + d
    }
  }
  # The square marker of an introgression sits halfway between its two lineages; when a branch runs through that place it is moved along
  # the dashed line to the nearest free place.
  for (v in which(isintro)) {
    par_y <- y[ed$from[ed$to == v]]; xi <- -nodes$age[v]
    y[v] <- mean(par_y)
    ee <- which(!into_intro_edge(ed, isintro))
    endv <- ifelse(virt[ee] > 0, virt[ee], ed$to[ee])
    on_line <- -nodes$age[ed$from[ee]] <= xi & xi <= c(-nodes$age, -nodes$age[ed$to[into_hyb]])[endv]
    rows <- y[endv[on_line]]
    cand_y <- unique(c(mean(par_y), if (diff(range(par_y)) > 0.5) seq(min(par_y) + 0.25, max(par_y) - 0.25, by = 0.25)))
    gap <- vapply(cand_y, function(c0) if (length(rows)) min(abs(rows - c0)) else Inf, numeric(1))    # distance to the nearest branch
    if (gap[1] <= 0.45 && any(gap > 0.45)) {
      score <- ifelse(gap > 0.45, pmin(gap, 0.75) - 0.05 * abs(cand_y - mean(par_y)), -Inf)
      y[v] <- cand_y[which.max(score)]
    }
  }

  xr <- c(-x$age, 0); pad <- 0.14 * x$age
  tips <- which(nodes$type %in% c("tip", "extinct", "unsampled", "missing"))
  ext <- nodes$type[tips] != "tip"
  graphics::plot.new()
  if (show.tip.label && length(tips) > 0) {      # the room at the right must be wide enough for the longest label (this matters for long labels, a large 'cex' or a narrow plot)
    need_in <- max(graphics::strwidth(nodes$label[tips], units = "inches", cex = cex)) + 0.12      # in inches: the label and the space between the end of the branch and the label
    pin_x <- graphics::par("pin")[1]
    pad <- max(pad, need_in * 1.03 * x$age / max(pin_x - need_in, 0.3 * pin_x))
  }
  xlim <- c(xr[1] - 0.03 * x$age, xr[2] + (if (show.tip.label) pad else 0.03 * x$age))
  graphics::plot.window(xlim = xlim, ylim = c(ntip + 0.5, 0.5))
  # the crosses: the extinctions (the ends of lineages before the present), with what went extinct (a species, or one subpopulation)
  dead <- tips[nodes$type[tips] == "extinct"]
  crosses <- data.frame(node = dead, x = (-nodes$age)[dead], y = rep(NA_real_, length(dead)),
                        kind = as.character(BDR_plot_end_kind(nodes$label[dead])), stringsAsFactors = FALSE)
  cst <- BDR_plot_cross_style
  has_x <- length(dead) > 0
  leg <- c(if (any(hyb)) "hybridization (round)", if (any(isintro)) "introgression (square, dashed)", if (has_x) "extinction (cross)")
  leg_lty <- c(if (any(hyb)) 1, if (any(isintro)) 2, if (has_x) 0)         # (line type 0: no line for the entry of the cross; NA would make legend() fail when it is the only entry)
  leg_pch <- c(if (any(hyb)) 16, if (any(isintro)) 15, if (has_x) cst$pch)
  leg_col <- c(if (any(hyb)) col.retic, if (any(isintro)) col.retic, if (has_x) col.tree)
  leg_ptlwd <- c(if (any(hyb)) 1, if (any(isintro)) 1, if (has_x) cst$lwd)
  if (length(leg) > 0) {            # room under the last row for the legend, so that it does not lie over a branch
    h_in <- abs(graphics::legend("bottomleft", legend = leg, plot = FALSE, cex = cex.legend)$rect$h) * graphics::par("pin")[2] / ntip      # (the y axis is reversed, so the height is negative)
    extra <- h_in * ntip / max(graphics::par("pin")[2] - h_in, 0.2 * graphics::par("pin")[2]) + 0.2
    graphics::plot.window(xlim = xlim, ylim = c(ntip + 0.5 + extra, 0.5))
  }
  graphics::axis(1, at = pretty(c(0, x$age)) * -1, labels = pretty(c(0, x$age)))
  graphics::title(main = main, xlab = "Time before present")

  draw_edge <- function(e, col, lty = 1) {
    f <- ed$from[e]; v <- if (virt[e] > 0) virt[e] else ed$to[e]
    graphics::segments(xpos[f], y[f], xpos[f], y[v], col = col, lwd = 1.4, lty = lty)
    graphics::segments(xpos[f], y[v], xpos[v], y[v], col = col, lwd = 1.4, lty = lty)
  }
  into_intro <- isintro[ed$to]
  for (e in which(!ed$reticulate | virt > 0)) draw_edge(e, col.tree)      # ordinary branches and the subpopulations that hybridize
  for (e in which(ed$reticulate & virt == 0 & !into_intro)) draw_edge(e, col.retic)
  for (e in which(into_intro)) draw_edge(e, col.retic, lty = 2)

  # A hybridization: a vertical line at the age of the hybridization joins the ends of the two subpopulations and the start of the hybrid.
  bars <- data.frame(node = hyb_nodes, ymin = rep(NA_real_, length(hyb_nodes)), ymax = rep(NA_real_, length(hyb_nodes)))
  for (k in seq_along(hyb_nodes)) {
    ys <- y[hyb_ends[[k]]]; bars$ymin[k] <- min(ys); bars$ymax[k] <- max(ys)
    graphics::segments(xpos[hyb_nodes[k]], min(ys), xpos[hyb_nodes[k]], max(ys), col = col.retic, lwd = 2.4)
  }

  graphics::points(xpos[hyb_nodes], y[hyb_nodes], pch = 16, col = col.retic, cex = 0.9)
  # The square markers of the introgressions.  The nodes are chosen with which(): xpos and y are longer than nn (the end points of the hybridizing subpopulations come after
  # the nn nodes), and a TRUE/FALSE index of length nn would be recycled over them and draw extra squares.  The markers are drawn from this data frame, which is also returned.
  squares <- data.frame(node = which(isintro)); squares$x <- xpos[squares$node]; squares$y <- y[squares$node]
  graphics::points(squares$x, squares$y, pch = 15, col = col.retic, cex = 0.9)
  # The crosses of the extinctions (of a species, or of one subpopulation of a species that lives on): in the color of the branches,
  # with a thick line.  The end of an unsampled subpopulation of an extant species, and the end of an extant species that is not in the sample
  # (type "missing", since 1.0.17), are at the present and have no cross.
  crosses$y <- y[crosses$node]
  BDR_plot_draw_crosses(crosses$x, crosses$y, col.tree)
  if (show.tip.label) {      # the label at a cross starts a little further to the right, so that it does not touch the cross
    graphics::text(xpos[tips] + (0.012 + 0.02 * (nodes$type[tips] == "extinct")) * x$age, y[tips], nodes$label[tips], adj = 0, cex = cex,
                   col = ifelse(ext, col.extinct, "black"))
  }
  if (length(leg) > 0) {
    graphics::legend("bottomleft", legend = leg, lty = leg_lty, pch = leg_pch, col = leg_col, pt.lwd = leg_ptlwd, bty = "n", cex = cex.legend)
  }
  out <- data.frame(id = nodes$id, x = xpos[seq_len(nn)], y = y[seq_len(nn)])
  attr(out, "bars") <- bars
  attr(out, "squares") <- squares
  attr(out, "crosses") <- crosses
  attr(out, "legend") <- leg
  invisible(out)
}

#' Plot the networks of a simulation
#'
#' Plots the network of all species including extinct ones (\code{tas}, left) and
#' the network of the extant species (\code{tes}, right) side by side.
#'
#' @param x A \code{bdrsim} object from \code{\link{BDR_sim}}.
#' @param which \code{"both"} (default), \code{"tes"} (extant species only) or
#'   \code{"tas"} (all species; an extinction is marked with a cross, see the section on crosses and labels of
#'   \code{\link{plot.bdrnet}}).
#' @param ... Passed on to \code{\link{plot.bdrnet}}.
#' @author Rampal S. Etienne & Bart Haegeman
#' @export
plot.bdrsim <- function(x, which = c("both", "tes", "tas"), ...) {
  which <- match.arg(which)
  if (which == "both") {
    op <- graphics::par(mfrow = c(1, 2)); on.exit(graphics::par(op))
    plot(x$tas, main = "All species (tas)", ...)
    plot(x$tes, main = "Extant species only (tes)", ...)
  } else if (which == "tes") {
    plot(x$tes, main = "Extant species only (tes)", ...)
  } else {
    plot(x$tas, main = "All species (tas)", ...)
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
