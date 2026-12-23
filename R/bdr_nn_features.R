# bdr_nn_features.R
#
# The 69 summary numbers of a network that BDR_NN gives to the neural network (design document BDR_NN_design.md, Section 6).
# Base R only.  The network is first rescaled to crown age 1, so that the numbers do not depend on the time unit.
#
#   group                    how many  what
#   size                      1        log of the number of tips
#   reticulations             6        log(1 + hybridizations), log(1 + introgressions), each per tip (2), two yes/no flags
#   branching times          12        quantiles of the ages of the subdivision nodes
#   lineages through time    20        log of the number of lineages at 20 equally spaced ages
#   terminal branches         7        five quantiles, mean, standard deviation
#   internal branches         7        the same
#   hybridization ages        6        minimum, quartiles, maximum, mean
#   introgression ages        3        minimum, median, maximum
#   parent branches of hybrids 4       minimum, median, maximum, mean of the positive branch lengths into hybridization nodes
#   descendants of hybrids    3        fraction of tips below a hybrid: mean, maximum, total (at most 1)
#
# A quantity that does not exist (no hybridization in the network) is set to 0; the two yes/no flags tell the network.

BDR_nn_feature_names <- function() {
  c("logS", "n_h", "n_i", "frac_h", "frac_i", "has_h", "has_i",
    paste0("sub_q", c(0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 95)),
    paste0("ltt", 1:20),
    paste0("term_q", c(10, 25, 50, 75, 90)), "term_mean", "term_sd",
    paste0("inter_q", c(10, 25, 50, 75, 90)), "inter_mean", "inter_sd",
    paste0("hyb_age_q", c(0, 25, 50, 75, 100)), "hyb_age_mean",
    paste0("int_age_q", c(0, 50, 100)),
    paste0("hpar_q", c(0, 50, 100)), "hpar_mean",
    "hchild_mean", "hchild_max", "hchild_sum")
}

#' The 69 summary numbers of a network (input of the neural network of BDR_NN)
#'
#' The summary numbers that \code{\link{BDR_NN}} gives to the neural network. Base R only.
#'
#' @param net A network of class \code{bdrnet} with a crown (two lineages at the root), e.g. \code{sim$tes} from \code{BDR_sim()}.
#' @param age Crown age used to rescale the branch lengths. Default: the age of the network.
#' @return A named numeric vector of length 69 without missing values: the log of the number of tips (1); log(1 + number of hybridizations),
#'   log(1 + number of introgressions), each per tip, and two yes/no flags (6); 12 quantiles of the ages of the subdivision nodes; the log of the number of
#'   lineages at 20 equally spaced ages; five quantiles, the mean and the standard deviation of the terminal and of the internal branch lengths (7 each);
#'   minimum, quartiles, maximum and mean of the ages of the hybridizations (6) and minimum, median and maximum of the ages of the introgressions (3);
#'   minimum, median, maximum and mean of the positive branch lengths into hybridization nodes (4); and the mean, maximum and sum (at most 1) of the fraction of tips
#'   below a hybridization node (3). All times are relative to the crown age. A quantity that does not exist is 0. (Models trained with missing species have a
#'   70th input, which \code{\link{BDR_NN}} adds: the log of the number of extant species divided by the number of tips.)
#' @export BDR_nn_features
BDR_nn_features <- function(net, age = net$age) BDR_nn_features_core(net, age, BDR_nn_bfs_limit)

# the work of BDR_nn_features(); bfs_limit (since 1.0.19) only chooses the method for the fraction of the tips below the hybridization nodes (both methods give the
# same numbers), so that the tests can compare the two methods on the same network
BDR_nn_features_core <- function(net, age, bfs_limit) {
  nd <- net$nodes; ed <- net$edges
  n <- nrow(nd); id <- match(ed$from, nd$id); to <- match(ed$to, nd$id)
  a <- nd$age / age; len <- ed$length / age                     # crown age = 1
  type <- nd$type
  is_tip <- type == "tip"; S <- sum(is_tip)
  sub <- a[type == "subdivision"]; is_hyb <- type == "hybridization"; hyb <- a[is_hyb]; int <- a[type == "introgression"]
  q <- function(x, p) if (length(x)) as.numeric(stats::quantile(x, p, names = FALSE, type = 7)) else rep(0, length(p))
  sdv <- function(x) if (length(x) > 1) stats::sd(x) else 0
  mn <- function(x) if (length(x)) mean(x) else 0
  # lineages through time: the root starts two lineages, +1 at a subdivision, -1 at a hybridization (two parent lineages end and one hybrid lineage begins)
  ea <- c(1, sub, hyb); ed_ <- c(2, rep(1, length(sub)), rep(-1, length(hyb)))
  o <- order(-ea); ea <- ea[o]; cnt <- cumsum(ed_[o])
  grid <- seq(0.975, 0.025, length.out = 20)
  k <- vapply(grid, function(t) sum(ea >= t), 0)
  ltt <- pmax(1, ifelse(k == 0, 2, cnt[pmax(k, 1)]))
  term <- len[to %in% which(is_tip)]
  inter <- len[type[to] == "subdivision" & len > 0]
  hp <- len[is_hyb[to]]; hp <- hp[hp > 0]
  # fraction of the tips below each hybridization node (every tip counted once, also if it can be reached along several paths).  A breadth-first search down the
  # network from every hybridization node costs (hybridization nodes) x (nodes); since 1.0.19 a network for which that product is above BDR_nn_bfs_limit is done
  # with BDR_nn_tips_below() (bit sets built from the children upwards, one pass), which gives exactly the same numbers.  (A simulated network with 505,518
  # hybridizations and 1 million nodes, from the far tail of the prior, took days with the search and takes about 10 seconds with the bit sets.)
  ch <- numeric(0)
  if (any(is_hyb)) {
    hv <- which(is_hyb)
    if (as.numeric(length(hv)) * n > bfs_limit) {
      ch <- BDR_nn_tips_below(id, to, n, is_tip, hv) / S
    } else {
      kids <- split(to, factor(id, levels = seq_len(n)))
      for (v in hv) {
        seen <- logical(n); seen[v] <- TRUE; fr <- v
        while (length(fr)) { nx <- unlist(kids[fr], use.names = FALSE); nx <- nx[!seen[nx]]; nx <- unique(nx); seen[nx] <- TRUE; fr <- nx }
        ch <- c(ch, sum(seen & is_tip) / S)
      }
    }
  }
  pl <- c(0.1, 0.25, 0.5, 0.75, 0.9)
  f <- c(log(S), log1p(length(hyb)), log1p(length(int)), length(hyb) / S, length(int) / S, as.numeric(length(hyb) > 0), as.numeric(length(int) > 0),
         q(sub, c(0, .05, .1, .2, .3, .4, .5, .6, .7, .8, .9, .95)),
         log(ltt),
         q(term, pl), mn(term), sdv(term),
         q(inter, pl), mn(inter), sdv(inter),
         q(hyb, c(0, .25, .5, .75, 1)), mn(hyb),
         q(int, c(0, .5, 1)),
         q(hp, c(0, .5, 1)), mn(hp),
         mn(ch), if (length(ch)) max(ch) else 0, if (length(ch)) min(1, sum(ch)) else 0)
  names(f) <- BDR_nn_feature_names()
  f
}

# Since 1.0.19: the limit above which BDR_nn_features() uses BDR_nn_tips_below() (hybridization nodes x nodes; both methods give the same numbers)
BDR_nn_bfs_limit <- 2e7

# Number of tips below every node in `targets` of a network (a directed acyclic graph), counting every tip once even if it can be reached along several paths.
# from, to: the edges as node numbers 1..n; is_tip: logical of length n.  The set of tips below a node is kept as a bit set (31 tips per integer; the 32nd bit is
# not used, because an integer with only that bit set is NA in R) and built from the children upwards in one pass over the nodes, children before parents.
# The work grows with (number of nodes) x (number of tips / 31), not with (number of target nodes) x (number of nodes) as a search from every target node does.
BDR_nn_tips_below <- function(from, to, n, is_tip, targets) {
  tips <- which(is_tip); S <- length(tips); W <- max(1L, (S + 30L) %/% 31L)
  # only the nodes that can be reached from a target need a bit set: a search down from all targets at once
  kids <- split(to, factor(from, levels = seq_len(n)))
  need <- logical(n); need[targets] <- TRUE; fr <- unique(targets)
  while (length(fr)) { nx <- unlist(kids[fr], use.names = FALSE); nx <- unique(nx[!need[nx]]); need[nx] <- TRUE; fr <- nx }
  nodes <- which(need)
  # an order with every child before its parents (among the needed nodes): repeatedly take the nodes whose children have all been placed
  sel <- need[from] & need[to]; f2 <- from[sel]; t2 <- to[sel]
  nkid <- tabulate(f2, n); pars <- split(f2, factor(t2, levels = seq_len(n)))
  ord <- integer(length(nodes)); k <- 0L; ready <- nodes[nkid[nodes] == 0L]
  while (length(ready)) {
    ord[k + seq_along(ready)] <- ready; k <- k + length(ready)
    p <- unlist(pars[ready], use.names = FALSE)
    if (!length(p)) break
    cnt <- table(p); pi <- as.integer(names(cnt)); nkid[pi] <- nkid[pi] - as.integer(cnt)
    ready <- unique(pi[nkid[pi] == 0L])
  }
  if (k != length(nodes)) stop("the network has a cycle")
  # bit sets, children first
  B <- matrix(0L, W, n); ti <- match(seq_len(n), tips)
  for (v in ord) {
    x <- integer(W)
    if (!is.na(ti[v])) { j <- ti[v] - 1L; w <- j %/% 31L + 1L; x[w] <- bitwShiftL(1L, j %% 31L) }
    for (c in kids[[v]]) x <- bitwOr(x, B[, c])
    B[, v] <- x
  }
  # count the bits of the targets: popcount of the two 16-bit halves from a table
  tab <- integer(65536L); s <- 0:65535; for (b in 0:15) tab <- tab + bitwAnd(bitwShiftR(s, b), 1L)
  X <- B[, targets, drop = FALSE]
  colSums(matrix(tab[bitwAnd(X, 65535L) + 1L] + tab[bitwShiftR(X, 16L) + 1L], nrow = W))
}
