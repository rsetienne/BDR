# bdr_examples.R
#
# Example networks and a simple self-test for the BDR package.

#' Example network of Figure 1 (left panel) of main.tex
#'
#' Two crown lineages hybridize into a new species S2, while both parents persist as
#' S1 and S3. The subdivisions that precede the hybridization are not seen in a reconstructed network,
#' so the hybridization is placed on the two lineages at its own age: each lineage has a node
#' of type \code{"attachment"} with a branch of length zero to the hybridization node.
#'
#' @param t_root Age of the crown.
#' @param t_hyb  Age of the hybridization.
#' @return A network of class \code{bdrnet} that can be used in \code{\link{bdr_loglik}}.
#' @export
bdr_example_network_fig1_left <- function(t_root = 5, t_hyb = 2) {
  stopifnot(t_root > t_hyb, t_hyb > 0)
  nodes <- data.frame(id = 1:7, age = c(t_root, t_hyb, t_hyb, t_hyb, 0, 0, 0),
                      type = c("root", "attachment", "attachment", "hybridization", "tip", "tip", "tip"),
                      label = c("", "", "", "", "S1", "S3", "S2"), stringsAsFactors = FALSE)
  edges <- data.frame(from = c(1, 1, 2, 2, 3, 3, 4), to = c(2, 3, 5, 4, 6, 4, 7))
  bdr_make_net(list(nodes = nodes, edges = edges), t_root, extant_only = FALSE)
}

#' Example network with an introgression
#'
#' Two crown lineages exchange genes (in both directions) through the subpopulations of two species,
#' without creating a new species. The subdivisions are not seen in a reconstructed network, so the
#' introgression is placed on the two lineages at its own age: each lineage has a node of type
#' \code{"attachment"} with a branch of length zero to the introgression node, which has two parents
#' and no child.
#'
#' @param t_root Age of the crown.
#' @param t_intro Age of the introgression.
#' @return A network of class \code{bdrnet} that can be used in \code{\link{bdr_loglik}}.
#' @export
bdr_example_network_introgression <- function(t_root = 5, t_intro = 2) {
  stopifnot(t_root > t_intro, t_intro > 0)
  nodes <- data.frame(id = 1:6, age = c(t_root, t_intro, t_intro, t_intro, 0, 0),
                      type = c("root", "attachment", "attachment", "introgression", "tip", "tip"),
                      label = c("", "", "", "", "S1", "S2"), stringsAsFactors = FALSE)
  edges <- data.frame(from = c(1, 1, 2, 2, 3, 3), to = c(2, 3, 5, 4, 6, 4))
  bdr_make_net(list(nodes = nodes, edges = edges), t_root, extant_only = FALSE)
}

#' Simple self-test for the BDR package
#'
#' Runs a few sanity checks: the state indexing, finite likelihoods of the example
#' networks, and \code{-Inf} for invalid parameters. (The statistical validation of
#' the likelihood and the simulator is in the tests of the package.)
#'
#' @return Invisibly TRUE if all tests pass; stops with an error otherwise.
#' @export
bdr_selftest <- function() {
  cat("Running BDR self-test...\n")
  pars <- c(0.3, 0.5, 0.05, 0.05, 0.3, 0.3, 20)
  pars2 <- c(nmax = 5, cond = 0, verbose = 0)

  cat("  Test 1: state indexing... ")
  nmax <- 4L; m <- 2L; p <- 3L
  tb <- bdr_state_table(m, p, nmax)
  idx <- bdr_idx(tb$mask, tb$a0, tb$n0, tb$n1, m, p, nmax)
  if (!identical(idx, seq_len(tb$d)) || tb$d != bdr_state_dim(m, p, nmax)) stop("index test FAILED")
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
