# bdr_examples.R
#
# Example networks and a simple self-test for the BDR package.

#' Example network of Figure 1 (left panel) of main.tex
#'
#' Two crown lineages each subdivide; the subpopulations hybridize into a new
#' species S2, while the parents persist as S1 and S3.
#'
#' @param t_root Age of the crown.
#' @param t_sub1 Age of the subdivision of the left crown lineage.
#' @param t_sub2 Age of the subdivision of the right crown lineage.
#' @param t_hyb  Age of the hybridization.
#' @return A network of class \code{bdrnet} that can be used in \code{\link{bdr_loglik}}.
#' @export
bdr_example_network_fig1_left <- function(t_root = 5, t_sub1 = 4, t_sub2 = 3, t_hyb = 2) {
  stopifnot(t_root > t_sub1, t_sub1 > t_sub2, t_sub2 > t_hyb, t_hyb > 0)
  nodes <- data.frame(id = 1:7, age = c(t_root, t_sub1, t_sub2, t_hyb, 0, 0, 0),
                      type = c("root", "subdivision", "subdivision", "hybridization", "tip", "tip", "tip"),
                      label = c("", "", "", "", "S1", "S3", "S2"), stringsAsFactors = FALSE)
  edges <- data.frame(from = c(1, 1, 2, 2, 3, 3, 4), to = c(2, 3, 5, 4, 6, 4, 7))
  bdr_make_net(list(nodes = nodes, edges = edges), t_root, extant_only = FALSE)
}

#' Example network with an introgression
#'
#' Two crown lineages each subdivide; the subpopulations introgress (exchange genes in
#' both directions) without creating a new species.  The introgression node has two
#' parents and no child.
#'
#' @param t_root Age of the crown.
#' @param t_sub1 Age of the subdivision of the left crown lineage.
#' @param t_sub2 Age of the subdivision of the right crown lineage.
#' @param t_intro Age of the introgression.
#' @return A network of class \code{bdrnet} that can be used in \code{\link{bdr_loglik}}.
#' @export
bdr_example_network_introgression <- function(t_root = 5, t_sub1 = 4, t_sub2 = 3, t_intro = 2) {
  stopifnot(t_root > t_sub1, t_sub1 > t_sub2, t_sub2 > t_intro, t_intro > 0)
  nodes <- data.frame(id = 1:6, age = c(t_root, t_sub1, t_sub2, t_intro, 0, 0),
                      type = c("root", "subdivision", "subdivision", "introgression", "tip", "tip"),
                      label = c("", "", "", "", "S1", "S2"), stringsAsFactors = FALSE)
  edges <- data.frame(from = c(1, 1, 2, 2, 3, 3), to = c(2, 3, 5, 4, 6, 4))
  bdr_make_net(list(nodes = nodes, edges = edges), t_root, extant_only = FALSE)
}

#' Simple self-test for the BDR package
#'
#' Runs a few sanity checks: the state indexing, finite likelihoods of the example
#' networks, and \code{-Inf} for invalid parameters.  (The statistical validation of
#' the likelihood and the simulator is in the tests of the package.)
#'
#' @return Invisibly TRUE if all tests pass; stops with an error otherwise.
#' @export
bdr_selftest <- function() {
  cat("Running BDR self-test...\n")
  pars <- c(0.3, 0.5, 0.05, 0.05, 0.3, 0.3, 20)
  pars2 <- c(nmax = 5, cond = 0, verbose = 0)

  cat("  Test 1: state indexing... ")
  nmax <- 4L; k <- 3L
  tb <- bdr_state_table(k, nmax)
  idx <- bdr_idx_vec(tb$n0, tb$n1, tb$a0, k, nmax)
  if (!identical(idx, seq_len(nrow(tb))) || nrow(tb) != bdr_state_dim(k, nmax)) stop("index test FAILED")
  for (i in c(1, 17, nrow(tb))) if (bdr_idx(tb$n0[i], tb$n1[i], tb$a0[i], k, nmax) != i) stop("index test FAILED")
  cat("PASS\n")

  cat("  Test 2: hybridization example has a finite likelihood... ")
  ll1 <- bdr_loglik(pars, pars2, bdr_example_network_fig1_left())
  if (!is.finite(ll1)) stop("hybridization example: loglik is not finite")
  cat(sprintf("PASS (ll = %.4f)\n", ll1))

  cat("  Test 3: introgression example has a finite likelihood... ")
  ll2 <- bdr_loglik(pars, pars2, bdr_example_network_introgression())
  if (!is.finite(ll2)) stop("introgression example: loglik is not finite")
  cat(sprintf("PASS (ll = %.4f)\n", ll2))

  cat("  Test 4: a reticulation is impossible without reticulation rates... ")
  if (bdr_loglik(c(0.3, 0.5, 0.05, 0.05, 0, 0, 20), pars2, bdr_example_network_fig1_left()) != -Inf) stop("FAILED")
  if (bdr_loglik(c(0.3, 0.5, 0.05, 0.05, 0, 0, 20), pars2, bdr_example_network_introgression()) != -Inf) stop("FAILED")
  cat("PASS\n")

  cat("  Test 5: -Inf for negative lambda... ")
  if (bdr_loglik(c(-0.3, pars[-1]), pars2, bdr_example_network_fig1_left()) != -Inf) stop("FAILED")
  cat("PASS\n")

  cat("All BDR self-tests passed.\n")
  invisible(TRUE)
}
