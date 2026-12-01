# bdr_newick.R
#
# Conversion of a network (class bdrnet) to Extended Newick format
# (Cardona, Rossello & Valiente 2008, IEEE/ACM TCBB 5: 454-463).
#
# In Extended Newick every reticulation (hybrid) node has two parents.  The
# node and everything below it is written ONCE, below one of its parents, and
# is labeled "#Hi" (placed after the closing parenthesis, or after the tip
# name if the hybrid node is a tip).  Under its other parent the hybrid node
# is written as a leaf consisting only of the label "#Hi".  Each occurrence
# carries the length of the branch from the respective parent, e.g.
#    ((A:1,(B:1)#H1:1):1,(#H1:1,C:1):1);
#
# TWO KINDS OF RETICULATION
# A hybridization creates a new species: the node has one child and is labeled
# "#H".  An introgression creates no species: the node has no child.  It is
# labeled with the standard type label "#LGT" (gene flow / lateral transfer) and
# written as a node with a single zero-length dummy leaf "i<k>" so that parsers
# accept it, e.g.
#    ((A:2,(i1:0)#LGT1:0):3,(B:2,#LGT1:0):3);
# The leaf i<k> marks the event; it is not a species.  A reticulation has no
# direction (introgression acts in both directions), so the two parents are
# interchangeable and the node is written in full below the first of them.
#
# BRANCHES OF LENGTH ZERO
# The two branches of an introgression have length ZERO: an attachment node on each of the two lineages that take part, at the age
# of the introgression, is joined to the introgression node, as in the example above.  The lineages go on through the attachment
# nodes.  The two branches into a hybridization node are lineages of positive length (the lineages of the two subpopulations
# that take part), e.g.
#    ((A:2,(H:1)#H1:1):1,(B:2,#H1:1):1);
# The writer needs no special code for this: the lengths come from the node ages of the network.

#' Convert a network to Extended Newick format
#'
#' @param net A network of class \code{bdrnet}, e.g. \code{sim$tes} or
#'   \code{sim$tas} from \code{\link{BDR_sim}}.
#' @param digits Number of significant digits of the branch lengths.
#' @details The two branches into an introgression node have length zero: each starts at an attachment node on the lineage of a
#'   subpopulation that takes part, at the age of the introgression, for example
#'   \code{((A:2,(i1:0)#LGT1:0):3,(B:2,#LGT1:0):3);}. The two branches into a hybridization node are lineages of
#'   positive length, for example \code{((A:2,(H:1)#H1:1):1,(B:2,#H1:1):1);}. The reader \code{\link{BDR_newick2net}} gives
#'   the same interpretation to the lengths.
#' @return A character string in Extended Newick format. Tips are named
#'   \code{t<species number>}. A hybridization node (which has a child) is labeled
#'   \code{#H1}, \code{#H2}, ... An introgression node (which has no child) is
#'   labeled \code{#LGT1}, \code{#LGT2}, ... and written as \code{(i1:0)#LGT1}: the
#'   zero-length leaf \code{i1} only marks the event and is not a species. The node
#'   is written in full below its first parent and as the leaf \code{#Hi} /
#'   \code{#LGTi} below the other.
#' @author Rampal S. Etienne & Bart Haegeman
#' @seealso \code{\link{BDR_sim}}
#' @export BDR_net2newick
BDR_net2newick <- function(net, digits = 8) {
  nn <- nrow(net$nodes)
  ed <- net$edges
  indeg <- tabulate(ed$to, nbins = nn); outdeg <- tabulate(ed$from, nbins = nn)
  hyb <- which(indeg >= 2 & outdeg >= 1)
  intro <- which(indeg >= 2 & outdeg == 0)
  hlabel <- rep(NA_character_, nn)
  hlabel[hyb]   <- paste0("#H",   seq_along(hyb))
  hlabel[intro] <- paste0("#LGT", seq_along(intro))
  dummy <- rep("", nn); dummy[intro] <- paste0("i", seq_along(intro))
  holder <- rep(NA_integer_, nn)                     # the incoming branch below which a reticulation is written in full
  for (v in c(hyb, intro)) holder[v] <- which(ed$to == v)[1]
  kids <- split(seq_len(nrow(ed)), factor(ed$from, levels = seq_len(nn)))
  fmt <- function(x) sprintf("%.*g", as.integer(digits), x)

  write_edge <- function(e) {
    v <- ed$to[e]; len <- ed$length[e]
    if (!is.na(hlabel[v]) && holder[v] != e) return(paste0(hlabel[v], ":", fmt(len)))   # reference leaf
    ke <- kids[[v]]
    inner <- if (length(ke)) paste0("(", paste(vapply(ke, write_edge, character(1)), collapse = ","), ")") else ""
    if (v %in% intro) inner <- paste0("(", dummy[v], ":0)")
    nm <- if (length(ke) == 0 && !(v %in% intro)) net$nodes$label[v] else ""
    paste0(inner, nm, if (!is.na(hlabel[v])) hlabel[v] else "", ":", fmt(len))
  }
  ke <- kids[[net$root]]
  paste0("(", paste(vapply(ke, write_edge, character(1)), collapse = ","), ");")
}
