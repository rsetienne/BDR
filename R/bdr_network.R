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

#' Check validity of a BDR network object
#'
#' @param net A network of class \code{bdrnet} (e.g. \code{sim$tes}).
#' @return Invisibly TRUE if valid; stops with an error message otherwise.  The
#'   likelihood requires a network of extant species only (all tips at the present).
#' @export bdr_network_check
bdr_network_check <- function(net) {
  if (!inherits(net, "bdrnet")) stop("net must be a network of class 'bdrnet' (e.g. sim$tes from bdr_sim())")
  bdr_net_prepare(net)
  invisible(TRUE)
}
