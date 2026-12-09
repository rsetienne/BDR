# bdr_examples.R
#
# Example networks and a simple self-test for the BDR package.

#' Example network of Figure 1 (left panel) of main.tex
#'
#' Two crown lineages hybridize into a new species S2, while both parents persist as
#' S1 and S3. Each crown lineage first subdivides (a node of the network); one of its two subpopulations continues as the
#' species (S1, S3) and the other takes part in the hybridization. The branches into the hybridization node have a positive length.
#'
#' @param t_root Age of the crown.
#' @param t_hyb  Age of the hybridization.
#' @param t_div  Age of the two subdivisions (older than the hybridization; default halfway between the crown and the hybridization).
#' @return A network of class \code{bdrnet} that can be used in \code{\link{BDR_loglik}}.
#' @export
BDR_example_network_fig1_left <- function(t_root = 5, t_hyb = 2, t_div = (t_root + t_hyb) / 2) {
  stopifnot(t_root > t_div, t_div > t_hyb, t_hyb > 0)
  nodes <- data.frame(id = 1:7, age = c(t_root, t_div, t_div, t_hyb, 0, 0, 0),
                      type = c("root", "subdivision", "subdivision", "hybridization", "tip", "tip", "tip"),
                      label = c("", "", "", "", "S1", "S3", "S2"), stringsAsFactors = FALSE)
  edges <- data.frame(from = c(1, 1, 2, 2, 3, 3, 4), to = c(2, 3, 5, 4, 6, 4, 7))
  BDR_make_net(list(nodes = nodes, edges = edges), t_root, extant_only = FALSE)
}

#' Example network with an introgression
#'
#' Two crown lineages exchange genes (in both directions) through a subpopulation of each, without creating a
#' new species. The introgression is placed on the two lineages at its own age: each lineage has a node of type
#' \code{"attachment"} with a branch of length zero to the introgression node, which has two parents
#' and no child.
#'
#' @param t_root Age of the crown.
#' @param t_intro Age of the introgression.
#' @return A network of class \code{bdrnet} that can be used in \code{\link{BDR_loglik}}.
#' @export
BDR_example_network_introgression <- function(t_root = 5, t_intro = 2) {
  stopifnot(t_root > t_intro, t_intro > 0)
  nodes <- data.frame(id = 1:6, age = c(t_root, t_intro, t_intro, t_intro, 0, 0),
                      type = c("root", "attachment", "attachment", "introgression", "tip", "tip"),
                      label = c("", "", "", "", "S1", "S2"), stringsAsFactors = FALSE)
  edges <- data.frame(from = c(1, 1, 2, 2, 3, 3), to = c(2, 3, 5, 4, 6, 4))
  BDR_make_net(list(nodes = nodes, edges = edges), t_root, extant_only = FALSE)
}

#' Simple self-test for the BDR package
#'
#' Runs a few sanity checks: the state indexing, finite likelihoods of the example
#' networks, and \code{-Inf} for invalid parameters. (The statistical validation of
#' the likelihood and the simulator is in the tests of the package.)
#'
#' @return Invisibly TRUE if all tests pass; stops with an error otherwise.
#' @export
BDR_selftest <- function() {
  cat("Running BDR self-test...\n")
  pars <- c(0.3, 0.5, 0.05, 0.05, 0.3, 0.3, 20)
  pars2 <- c(nmax = 5, cond = 0, verbose = 0)

  cat("  Test 1: state indexing... ")
  nmax <- 4L; rad <- c(2L, 5L); L <- 3L
  tb <- BDR_state_table(rad, L, nmax)
  idx <- BDR_dst(rad, L, nmax, tb$dig, tb$a0, tb$q, tb$n0, tb$n1, tb$d)
  if (!identical(idx, seq_len(tb$d)) || tb$d != BDR_state_dim(rad, L, nmax)) stop("index test FAILED")
  cat("PASS\n")

  cat("  Test 2: hybridization example has a finite likelihood... ")
  ll1 <- BDR_loglik(pars, pars2, BDR_example_network_fig1_left())
  if (!is.finite(ll1)) stop("hybridization example: loglik is not finite")
  cat(sprintf("PASS (ll = %.4f)\n", ll1))

  cat("  Test 3: introgression example has a finite likelihood... ")
  ll2 <- BDR_loglik(pars, pars2, BDR_example_network_introgression())
  if (!is.finite(ll2)) stop("introgression example: loglik is not finite")
  cat(sprintf("PASS (ll = %.4f)\n", ll2))

  cat("  Test 4: a reticulation is impossible without reticulation rates... ")
  if (BDR_loglik(c(0.3, 0.5, 0.05, 0.05, 0, 0, 20), pars2, BDR_example_network_fig1_left()) != -Inf) stop("FAILED")
  if (BDR_loglik(c(0.3, 0.5, 0.05, 0.05, 0, 0, 20), pars2, BDR_example_network_introgression()) != -Inf) stop("FAILED")
  cat("PASS\n")

  cat("  Test 5: -Inf for negative lambda... ")
  if (BDR_loglik(c(-0.3, pars[-1]), pars2, BDR_example_network_fig1_left()) != -Inf) stop("FAILED")
  cat("PASS\n")

  cat("All BDR self-tests passed.\n")
  invisible(TRUE)
}
