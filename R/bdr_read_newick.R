# bdr_read_newick.R
#
# Reading a network in Extended Newick format (the format written by bdr_net2newick) into a
# bdrnet object.  This is the inverse of bdr_net2newick: branch lengths become node ages, a node
# with the label #H<k> becomes a hybridization node and a node with the label #LGT<k> becomes an
# introgression node (the zero-length dummy leaf that marks it is removed).  A branch of length zero
# into a reticulation node marks an attachment: the lineage at its start continues, and the
# reticulation is placed on it at the age of the reticulation (see bdr_loglik_net.R).

#' Read a network in Extended Newick format
#'
#' Converts a network written in Extended Newick format (Cardona, Rossello & Valiente 2008) to a
#' network of class \code{bdrnet}, the class that \code{\link{bdr_loglik}} and \code{\link{bdr_ML}}
#' take. It is the inverse of \code{\link{bdr_net2newick}}.
#'
#' @details
#' The branch lengths must be times, in the same unit for the whole network. The age of a node is
#' the age of the root minus its distance from the root. The two paths from the root to a
#' reticulation node must have the same length (within \code{tol}); otherwise the network is not
#' time-scaled and an error is given.
#'
#' A reticulation node has the label \code{#H<k>} (hybridization: a new species, so the node has a
#' child) or \code{#LGT<k>} (introgression: no new species). Each label occurs twice. The node is
#' written in full below one of its parents and as a leaf that consists only of the label below
#' the other. An introgression node is written with a zero-length dummy leaf, for example
#' \code{(i1:0)#LGT1:0}; the dummy leaf only marks the event, is not a species and is removed.
#'
#' The branches into a reticulation node say how the reticulation is attached to the lineages.
#' The subdivision of a species that precedes a reticulation is never seen in a reconstructed
#' network, and the time between the subdivision and the reticulation is unknown. The reticulation is
#' therefore placed at its own age on the lineages of the species that take part in it. If a species
#' continues after the reticulation (it has extant descendants of its own), the branch into the
#' reticulation node starts on its lineage and has length \emph{zero}. If the species has no
#' extant descendants after the reticulation (a parent of a hybrid that is a lineage of its own only up to
#' the hybridization), the branch has a positive length and starts at the node where that lineage began.
#' For example, a hybridization between two species that both continue is
#' \code{((A:2,(H:2)#H1:0):3,(B:2,#H1:0):3);} (the hybrid species is H), and
#' an introgression between two species that both continue is
#' \code{((A:2,(i1:0)#LGT1:0):3,(B:2,#LGT1:0):3);}.
#' An introgression needs two branches of length zero: an introgression with a partner that has no
#' extant descendants leaves no trace in the network. A branch of length zero cannot end anywhere
#' else. The likelihood integrates over the unknown times of the subdivisions; the lengths of the
#' branches of positive length matter (they are lineages), and the zero lengths mark the
#' attachment, not a waiting time of zero.
#'
#' The outermost pair of parentheses is the root. If the root has a branch length larger than zero,
#' the network gets a stem: a root with one child. Lines that start with \code{#} are comments and
#' are skipped. Names of tips cannot contain the characters \code{( ) , : ;} and \code{#}, and
#' quoted names are not supported. A tip with the label of a hybrid (\code{A#H1:1}) is an error:
#' in the BDR model the hybridization precedes the hybrid species, so write \code{(A:1)#H1:0}.
#'
#' Tips at age 0 are extant species. A tip with a positive age is given the node type
#' \code{"extinct"}; such a network (like \code{sim$tas}) cannot be used in
#' \code{\link{bdr_loglik}}, which needs extant species only. The reader does not check the
#' other requirements of the likelihood (use \code{\link{bdr_network_check}}).
#'
#' @param text A character string with the Extended Newick text, or the path of a file that
#'   contains it.
#' @param age The age of the root (the crown age, or the stem age if the root has a branch length
#'   larger than zero). Default \code{NULL}: the longest distance from the root to a tip.
#'   If given, it must agree with the branch lengths.
#' @param tol Relative tolerance (relative to the age of the root) for the ages of reticulation
#'   nodes along their two paths, for the age of the root and for ages of tips that are set to 0.
#' @return A network of class \code{bdrnet}, with the same elements as \code{sim$tes} from
#'   \code{\link{bdr_sim}}. The type of a branching node is cosmetic (the likelihood sums over
#'   the attachments: a node with a branch of length zero to a reticulation node gets the type
#'   \code{"attachment"}, any other branching node the type \code{"speciation"}.
#' @author Rampal S. Etienne & Bart Haegeman
#' @seealso \code{\link{bdr_net2newick}}, \code{\link{bdr_network_check}},
#'   \code{\link{bdr_ML}}
#' @references Cardona, G., Rossello, F. & Valiente, G. (2008). Extended Newick: it is time for a
#'   standard representation of phylogenetic networks. IEEE/ACM Transactions on Computational
#'   Biology and Bioinformatics 5: 454-463.
#' @examples
#' # a hybridization between two species that both continue (the hybrid is H)
#' net <- bdr_newick2net("((A:2,(H:2)#H1:0):3,(B:2,#H1:0):3);")
#' net
#' net$reticulations
#' bdr_net2newick(net)
#' # an introgression between two species that both continue
#' bdr_newick2net("((A:2,(i1:0)#LGT1:0):3,(B:2,#LGT1:0):3);")
#' @export bdr_newick2net
bdr_newick2net <- function(text, age = NULL, tol = 1e-6) {
  if (!is.character(text) || length(text) < 1 || anyNA(text)) {
    stop("text must be a character string with an Extended Newick network, or the path of a file that contains one")
  }
  if (length(text) == 1 && !grepl("[(;]", text) && file.exists(text)) text <- readLines(text, warn = FALSE)
  text <- text[!grepl("^[[:space:]]*#", text)]
  s <- gsub("[\r\n\t]", "", paste(text, collapse = ""))
  if (!grepl(";[[:space:]]*$", s)) stop("The Newick text must end with a semicolon")
  s <- sub(";[[:space:]]*$", "", s)
  tok <- trimws(regmatches(s, gregexpr("[(),:]|[^(),:]+", s))[[1]])
  tok <- tok[nzchar(tok)]
  if (!length(tok) || tok[1] != "(") stop("The network must start with an opening parenthesis")
  ntok <- length(tok)

  # ---- parse: nodes and edges as they occur in the text; a reticulation label is one node ----
  pos <- 1L
  lab <- character(0); retl <- character(0); defined <- logical(0)
  ef <- integer(0); et <- integer(0); el <- numeric(0)
  ret_id <- new.env()
  peek <- function() if (pos <= ntok) tok[pos] else ""
  new_node <- function(name, ret) {
    lab <<- c(lab, name); retl <<- c(retl, ret); defined <<- c(defined, FALSE)
    length(lab)
  }
  parse_subtree <- function() {
    kids <- integer(0); klen <- numeric(0)
    if (peek() == "(") {
      pos <<- pos + 1L
      repeat {
        k <- parse_subtree()
        if (is.na(k$len)) stop("Every branch needs a length (a branch without length near token ", pos, ")")
        kids <- c(kids, k$id); klen <- c(klen, k$len)
        p <- peek()
        if (p == ",") {
          pos <<- pos + 1L
        } else if (p == ")") {
          pos <<- pos + 1L
          break
        } else {
          stop("Newick syntax error: expected ',' or ')' near token ", pos)
        }
      }
    }
    name <- ""
    if (!(peek() %in% c("(", ")", ",", ":", ""))) {
      name <- tok[pos]; pos <<- pos + 1L
    }
    len <- NA_real_
    if (peek() == ":") {
      len <- suppressWarnings(as.numeric(if (pos + 1L <= ntok) tok[pos + 1L] else NA))
      if (is.na(len)) stop("Newick syntax error: a branch length is not a number near token ", pos)
      pos <<- pos + 2L
    }
    parts <- regmatches(name, regexec("^([^#]*)#(.+)$", name))[[1]]
    if (length(parts) == 3) { nm <- parts[2]; rl <- parts[3] } else { nm <- name; rl <- "" }
    full <- length(kids) > 0 || nzchar(nm)
    if (nzchar(rl)) {
      id <- ret_id[[rl]]
      if (is.null(id)) { id <- new_node("", rl); ret_id[[rl]] <- id }
      if (full) {
        if (defined[id]) stop("The reticulation node #", rl, " is written in full twice")
        defined[id] <<- TRUE; lab[id] <<- nm
      }
    } else {
      id <- new_node(nm, "")
    }
    for (j in seq_along(kids)) { ef <<- c(ef, id); et <<- c(et, kids[j]); el <<- c(el, klen[j]) }
    list(id = id, len = len)
  }
  top <- parse_subtree()
  if (pos <= ntok) stop("Unexpected text after the end of the network, near token ", pos)
  root <- top$id
  if (!is.na(top$len) && top$len < 0) stop("The root has a negative branch length")
  if (!is.na(top$len) && top$len > 0) {                       # a stem: a root above the outermost node
    stem <- new_node("", ""); ef <- c(ef, stem); et <- c(et, root); el <- c(el, top$len); root <- stem
  }

  # ---- reticulation nodes ----
  isret <- nzchar(retl)
  if (any(isret & !defined)) {
    stop("The reticulation node #", retl[isret & !defined][1], " occurs only as a leaf: it is never written in full")
  }
  kind <- rep("", length(lab))
  kind[isret & grepl("^H[0-9]*$", retl)] <- "hybridization"
  kind[isret & grepl("^LGT[0-9]*$", retl)] <- "introgression"
  if (any(isret & kind == "")) {
    stop("Unknown reticulation label #", retl[isret & kind == ""][1], ": use #H<k> (hybridization) or #LGT<k> (introgression)")
  }
  drop <- rep(FALSE, length(lab)); dropedge <- rep(FALSE, length(ef))
  for (v in which(isret)) {
    nin <- sum(et == v)
    if (nin != 2) stop("The reticulation node #", retl[v], " occurs ", nin, " time(s) as a branch end; it needs exactly two parents")
    out <- which(ef == v)
    if (kind[v] == "hybridization") {
      if (length(out) == 0) stop("The hybrid node #", retl[v], " has no child. In the BDR model the hybridization precedes the hybrid species, so write (", lab[v], ":length)#", retl[v], ":length")
    } else if (length(out) == 1) {                           # introgression with a dummy leaf
      w <- et[out]
      if (any(ef == w) || el[out] != 0) stop("The introgression node #", retl[v], " must have no child, or a single leaf with branch length 0")
      drop[w] <- TRUE; dropedge[out] <- TRUE
    } else if (length(out) > 1) {
      stop("The introgression node #", retl[v], " has more than one child")
    }
  }
  ef <- ef[!dropedge]; et <- et[!dropedge]; el <- el[!dropedge]
  keep <- which(!drop); newid <- integer(length(lab)); newid[keep] <- seq_along(keep)
  lab <- lab[keep]; retl <- retl[keep]; kind <- kind[keep]; root <- newid[root]
  ef <- newid[ef]; et <- newid[et]
  n <- length(lab)

  # ---- distances from the root, in topological order ----
  rem <- tabulate(et, nbins = n); queue <- root; ord <- integer(0)
  while (length(queue)) {
    v <- queue[1]; queue <- queue[-1]; ord <- c(ord, v)
    for (w in et[ef == v]) { rem[w] <- rem[w] - 1L; if (rem[w] == 0L) queue <- c(queue, w) }
  }
  if (length(ord) != n) stop("The network contains a cycle or a node that cannot be reached from the root")
  dist <- rep(NA_real_, n); dist[root] <- 0; mismatch <- 0
  for (v in ord[-1]) {
    cand <- dist[ef[et == v]] + el[et == v]
    dist[v] <- cand[1]
    if (length(cand) > 1) mismatch <- max(mismatch, abs(cand[1] - cand[2]))
  }
  rootage <- max(dist)
  if (!is.null(age)) {
    if (!is.numeric(age) || length(age) != 1 || !(age > 0)) stop("age must be a positive number")
    if (abs(age - rootage) > tol * max(age, rootage)) {
      stop("The age of the root (", age, ") does not agree with the longest distance from the root to a tip (", rootage, ")")
    }
    rootage <- age
  }
  if (mismatch > tol * rootage) {
    stop("The network is not time-scaled: the two paths from the root to a reticulation node differ in length by ",
         format(mismatch, digits = 3), " (relative to the root age: ", format(mismatch / rootage, digits = 3), ")")
  }
  nage <- rootage - dist
  nage[abs(nage) <= tol * rootage] <- 0
  # A branch of length zero joins a lineage that continues to a reticulation node: both ends have the same
  # age.  Branch lengths that are written with a limited number of digits can leave a tiny difference in the ages
  # of the two ends (a tiny positive branch length would turn an attachment into a ghost parent), so the age of
  # the attachment node is set equal to the age of the reticulation node.
  zero_e <- which(el <= tol * rootage & tabulate(et, nbins = n)[et] >= 2)
  nage[ef[zero_e]] <- nage[et[zero_e]]

  # ---- the network: nodes in topological order (root first), node types, and bdr_make_net ----
  newpos <- integer(n); newpos[ord] <- seq_len(n)
  indeg <- tabulate(et, nbins = n); outdeg <- tabulate(ef, nbins = n)
  type <- rep("speciation", n)
  type[outdeg == 0] <- ifelse(nage[outdeg == 0] == 0, "tip", "extinct")
  type[indeg >= 2] <- ifelse(outdeg[indeg >= 2] == 0, "introgression", "hybridization")
  zero_in <- ef[el <= tol * rootage & indeg[et] >= 2]            # nodes with a branch of length zero to a reticulation node
  type[zero_in] <- "attachment"
  type[root] <- "root"
  nodes <- data.frame(id = seq_len(n), age = nage[ord], type = type[ord],
                      label = ifelse(outdeg[ord] == 0 & indeg[ord] == 1, lab[ord], ""),
                      stringsAsFactors = FALSE)
  edges <- data.frame(from = newpos[ef], to = newpos[et])
  bdr_make_net(list(nodes = nodes, edges = edges), rootage, extant_only = FALSE)
}
