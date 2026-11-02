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

bdr_nn_feature_names <- function() {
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
#' @param net A network of class \code{bdrnet} with a crown (two lineages at the root), e.g. \code{sim$tes} from \code{bdr_sim()}.
#' @param age Crown age used to rescale the branch lengths. Default: the age of the network.
#' @return A named numeric vector of length 69 without missing values. See the comments at the top of the source file for the groups.
#' @export bdr_nn_features
bdr_nn_features <- function(net, age = net$age) {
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
  # fraction of the tips below each hybridization node (breadth-first search down the network)
  ch <- numeric(0)
  if (any(is_hyb)) {
    kids <- split(to, factor(id, levels = seq_len(n)))
    for (v in which(is_hyb)) {
      seen <- logical(n); seen[v] <- TRUE; fr <- v
      while (length(fr)) { nx <- unlist(kids[fr], use.names = FALSE); nx <- nx[!seen[nx]]; nx <- unique(nx); seen[nx] <- TRUE; fr <- nx }
      ch <- c(ch, sum(seen & is_tip) / S)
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
  names(f) <- bdr_nn_feature_names()
  f
}
