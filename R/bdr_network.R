# bdr_network.R
#
# Networks are objects of class "bdrnet": a list with
#   nodes  data.frame (id, age, type, label); age = time before the present
#   edges  data.frame (from, to, length, reticulate)
#   age    crown (or stem) age;  root  id of the root node
#   reticulations  table of the reticulation nodes
# Node degrees (number of parents / number of children):
#   root 0/2 (crown) or 0/1 (stem), branching node 1/2, tip 1/0,
#   hybridization node 2/1 (a new species), introgression node 2/0 (no new species).
# The lineages of the network are lineages of subpopulations.  A branching node is the subdivision of a population (it is seen
# if both new subpopulations have sampled descendants).  The two branches into a hybridization node are lineages of POSITIVE
# length.  An introgression is joined to the two lineages that take part at the AGE OF THE INTROGRESSION: each lineage has a node
# of type "attachment" (1 parent, 2 children) with a branch of length ZERO to the introgression node.

#' Check validity of a BDR network object
#'
#' @param net A network of class \code{bdrnet} (e.g. \code{sim$tes}).
#' @return Invisibly TRUE if valid; stops with an error message otherwise. The
#'   likelihood requires a network of extant species only (all tips at the present), in which
#'   a reticulation is joined to its parents as described in \code{\link{bdr_newick2net}}: the
#'   two branches into a hybridization node have positive length, and the two branches into an
#'   introgression node have length zero (they start at attachment nodes on the two lineages).
#' @export bdr_network_check
bdr_network_check <- function(net) {
  if (!inherits(net, "bdrnet")) stop("net must be a network of class 'bdrnet' (e.g. sim$tes from bdr_sim())")
  bdr_net_prepare(net)
  invisible(TRUE)
}
