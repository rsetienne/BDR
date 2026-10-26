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
# Subdivisions are not seen in a reconstructed network.  A reticulation node is joined to the lineages of the
# species that take part in it at the AGE OF THE RETICULATION:
#   a species that continues after the reticulation has a node of type "attachment" on its lineage (1 parent,
#   2 children) with a branch of length ZERO to the reticulation node;
#   a species without extant descendants after the reticulation (a ghost parent of a hybrid) has a branch of
#   POSITIVE length into the reticulation node, from the node where its lineage began.
# An introgression has two attachments (an introgression with a ghost partner leaves no trace).

#' Check validity of a BDR network object
#'
#' @param net A network of class \code{bdrnet} (e.g. \code{sim$tes}).
#' @return Invisibly TRUE if valid; stops with an error message otherwise. The
#'   likelihood requires a network of extant species only (all tips at the present), in which
#'   a reticulation is joined to its parents as described in \code{\link{bdr_newick2net}}: a
#'   branch of length zero from a lineage that continues (an attachment), or a branch of positive
#'   length from a parent without extant descendants after the event (hybridizations only; an
#'   introgression needs two branches of length zero).
#' @export bdr_network_check
bdr_network_check <- function(net) {
  if (!inherits(net, "bdrnet")) stop("net must be a network of class 'bdrnet' (e.g. sim$tes from bdr_sim())")
  bdr_net_prepare(net)
  invisible(TRUE)
}
