# bdr_sim.R
#
# Forward-in-time simulation of the extended birth-death-reticulation model
# (Section 3 of main.tex), in the style of DDD::dd_sim.
#
# MODEL (identical to the master equation used in bdr_loglik)
# -----------------------------------------------------------
# State: every extant species is a 0-species (no subpopulation) or a
# 1-species (one subpopulation).  N = total number of species.
# Per-capita / per-pair event rates (diversity-dependence through bdr_rates):
#   speciation          every species            lambda(N)
#   subdivision         every 0-species          lambda_s(N)   0 -> 1
#   extinction          every species            mu(N)         (also kills subpop.)
#   subpop. extinction  every 1-species          mu_s(N)       1 -> 0
#   hybridization       every PAIR of 1-species  eta_h(N)
#   introgression       every PAIR of 1-species  eta_i(N)
#
# EVENT CONSEQUENCES
#   speciation of a 0-species : new 0-species daughter; parent stays 0-species.
#   speciation of a 1-species : the SUBPOPULATION becomes the new species
#                               (0-species); the parent becomes a 0-species.
#                               (net effect n0 + 2, n1 - 1, as in main.tex).
#                               In the network this is a node at the time of
#                               speciation, exactly as for a 0-species.
#   subdivision               : 0-species -> 1-species.
#   hybridization of A and B  : the subpopulations of A and B merge into a NEW
#                               0-species H; A and B become 0-species
#                               (net effect n0 + 3, n1 - 2).
#   introgression of A and B  : the subpopulations of A and B exchange genes (in
#                               both directions, so there is no donor and no
#                               recipient) and are used up; A and B become
#                               0-species.  NO new species is created
#                               (net effect n0 + 2, n1 - 2).
#
# NETWORK BOOKKEEPING
#   Subdivisions are not recorded in the network: nobody sees a subpopulation until it is used.
#   A speciation creates a node.  A hybridization or an introgression creates, for each of the two
#   species that take part (the hosts), a node of type "attachment" on the lineage of the host AT THE
#   AGE OF THE EVENT, with a branch of length zero to the reticulation node.  The lineage of the host
#   goes on through the attachment node.  A hybridization is a reticulation node with two parents and
#   one child (the hybrid species).  An introgression is a reticulation node with two parents and
#   NO child.
#
# OBSERVED NETWORK (tes)
#   Lineages without extant descendants are pruned.  The attachment node of a host is kept when the
#   lineage of the host continues with extant descendants of its own.  If the host has no such
#   descendants (it is a "ghost" parent of a hybrid), the attachment node is suppressed, and the
#   branch into the hybridization node starts at the last node of the host lineage before the event and
#   has a positive length.  An introgression leaves no descendants; it is kept only if BOTH hosts have
#   extant descendants of their own, so both of its branches have length zero.  An introgression with
#   a partner that has no extant descendants leaves no trace.  Branches into a hybridization node are
#   descent branches and are kept when the hybrid has extant descendants.

# -----------------------------------------------------------------------
# One forward simulation; returns the complete (unpruned) graph
# -----------------------------------------------------------------------
bdr_sim_once <- function(pars, age, soc) {
  node_age <- numeric(0); node_type <- character(0); node_label <- character(0)
  edge_from <- integer(0); edge_to <- integer(0)
  new_node <- function(a, type, label = "") {
    node_age   <<- c(node_age, a)
    node_type  <<- c(node_type, type)
    node_label <<- c(node_label, label)
    length(node_age)
  }
  add_edge <- function(f, t) {
    edge_from <<- c(edge_from, f)
    edge_to   <<- c(edge_to, t)
  }

  # species bookkeeping (vectors indexed by species id)
  sp_type <- integer(0)      # 0 or 1
  sp_cur  <- integer(0)      # node at which the current main edge starts
  sp_alive <- logical(0)
  Lp1 <- integer(0); Lp2 <- integer(0); Lorigin <- character(0)
  Lbirth <- numeric(0); Ldeath <- numeric(0)
  new_species <- function(cur, parent1, parent2, origin, t) {
    sp_type  <<- c(sp_type, 0L);  sp_cur <<- c(sp_cur, cur)
    sp_alive <<- c(sp_alive, TRUE)
    Lp1 <<- c(Lp1, parent1); Lp2 <<- c(Lp2, parent2)
    Lorigin <<- c(Lorigin, origin); Lbirth <<- c(Lbirth, age - t)
    Ldeath <<- c(Ldeath, -1)
    length(sp_type)
  }

  ev_age <- numeric(0); ev_type <- character(0)
  ev_sp1 <- integer(0); ev_sp2 <- integer(0)
  log_event <- function(t, type, s1, s2 = NA_integer_) {
    ev_age <<- c(ev_age, age - t); ev_type <<- c(ev_type, type)
    ev_sp1 <<- c(ev_sp1, s1);      ev_sp2  <<- c(ev_sp2, s2)
  }
  pick <- function(v) v[sample.int(length(v), 1)]   # safe also when length(v) == 1
  # a node of type "attachment" on the lineage of species s at age a: the lineage goes on through it
  add_attachment <- function(s, a) {
    u <- new_node(a, "attachment")
    add_edge(sp_cur[s], u); sp_cur[s] <<- u
    u
  }

  root <- new_node(age, "root")
  new_species(root, NA_integer_, NA_integer_, "crown", 0)
  if (soc == 2) new_species(root, NA_integer_, NA_integer_, "crown", 0)

  t <- 0
  repeat {
    alive <- which(sp_alive)
    N <- length(alive)
    if (N == 0) return(NULL)                       # complete extinction
    n1 <- sum(sp_type[alive] == 1L); n0 <- N - n1
    r <- bdr_rates(pars, N)
    rates <- c(spec   = r$lambda  * N,
               subd   = r$lambdas * n0,
               ext    = r$mu      * N,
               subext = r$mus     * n1,
               hyb    = r$etah    * n1 * (n1 - 1) / 2,
               intro  = r$etai    * n1 * (n1 - 1) / 2)
    R <- sum(rates)
    if (R <= 0) break
    t <- t + stats::rexp(1, R)
    if (t > age) break
    ev <- sample.int(6, 1, prob = rates)
    a  <- age - t                                    # age (time before present) of event

    if (ev == 1) {                                   # ---- speciation
      s <- pick(alive)
      u <- new_node(a, "speciation")
      add_edge(sp_cur[s], u); sp_cur[s] <- u
      d <- new_species(u, s, NA_integer_, "speciation", t)
      sp_type[s] <- 0L                               # (a 1-species: its subpopulation became the daughter)
      log_event(t, "speciation", s, d)

    } else if (ev == 2) {                            # ---- subdivision (not recorded in the network)
      s <- pick(alive[sp_type[alive] == 0L])
      sp_type[s] <- 1L
      log_event(t, "subdivision", s)

    } else if (ev == 3) {                            # ---- extinction
      s <- pick(alive)
      u <- new_node(a, "extinct", paste0("t", s))
      add_edge(sp_cur[s], u)
      sp_alive[s] <- FALSE; Ldeath[s] <- a
      log_event(t, "extinction", s)

    } else if (ev == 4) {                            # ---- subpopulation extinction (not recorded)
      s <- pick(alive[sp_type[alive] == 1L])
      sp_type[s] <- 0L
      log_event(t, "subpop_extinction", s)

    } else if (ev == 5) {                            # ---- hybridization
      ab <- sample(alive[sp_type[alive] == 1L], 2)
      A <- ab[1]; B <- ab[2]
      uA <- add_attachment(A, a); uB <- add_attachment(B, a)   # attachment nodes on the lineages of the hosts
      h <- new_node(a, "hybridization")
      add_edge(uA, h); add_edge(uB, h)               # branches of length zero
      H <- new_species(h, A, B, "hybridization", t)
      sp_type[c(A, B)] <- 0L
      log_event(t, "hybridization", A, B)

    } else {                                         # ---- introgression (no new species)
      ab <- sample(alive[sp_type[alive] == 1L], 2)
      A <- ab[1]; B <- ab[2]
      uA <- add_attachment(A, a); uB <- add_attachment(B, a)
      u <- new_node(a, "introgression")
      add_edge(uA, u); add_edge(uB, u)
      sp_type[c(A, B)] <- 0L
      log_event(t, "introgression", A, B)
    }
  }

  # ---- present: one tip per extant species
  for (s in which(sp_alive)) {
    u <- new_node(0, "tip", paste0("t", s))
    add_edge(sp_cur[s], u)
  }
  list(
    nodes  = data.frame(id = seq_along(node_age), age = node_age,
                        type = node_type, label = node_label,
                        stringsAsFactors = FALSE),
    edges  = data.frame(from = edge_from, to = edge_to),
    L      = data.frame(species = seq_along(sp_type), parent1 = Lp1, parent2 = Lp2,
                        origin = Lorigin, birth_age = Lbirth, death_age = Ldeath,
                        stringsAsFactors = FALSE),
    events = data.frame(age = ev_age, event = ev_type, species1 = ev_sp1,
                        species2 = ev_sp2, stringsAsFactors = FALSE),
    n_extant = sum(sp_alive)
  )
}


# -----------------------------------------------------------------------
# Graph -> network: optional pruning of extinct lineages, suppression of
# nodes with one parent and one child, computation of branch lengths.
# Node ids are topologically ordered (from < to) by construction.
# In the pruned network an attachment node whose host has no extant descendants of its own
# (its lineage does not continue) is suppressed together with its other branch: the branch into the
# hybridization node then starts at the previous node of the host lineage and has a positive length.
# An introgression is kept only if both attachment nodes are kept.
# -----------------------------------------------------------------------
bdr_make_net <- function(g, age, extant_only) {
  nodes <- g$nodes; ef <- g$edges$from; et <- g$edges$to
  n <- nrow(nodes)
  keep <- rep(TRUE, n)
  if (extant_only) {
    # a node is observed if it has extant descendants; the branches into an introgression node
    # do not count (an introgression has no descendants)
    isintro <- nodes$type == "introgression"
    ok <- nodes$type == "tip"
    kids <- split(et[!isintro[et]], factor(ef[!isintro[et]], levels = seq_len(n)))
    for (v in rev(seq_len(n))) if (!ok[v] && length(kids[[v]]) && any(ok[kids[[v]]])) ok[v] <- TRUE
    # an introgression is kept if and only if both parent lineages are observed
    for (v in which(isintro)) ok[v] <- all(ok[ef[et == v]])
    keep <- ok
    sel <- keep[ef] & keep[et]
    ef <- ef[sel]; et <- et[sel]
  }
  # suppress nodes with exactly one parent and one child
  for (v in which(keep)) {
    iin <- which(et == v); iout <- which(ef == v)
    if (length(iin) == 1 && length(iout) == 1) {
      et[iin] <- et[iout]
      ef <- ef[-iout]; et <- et[-iout]
      keep[v] <- FALSE
    }
  }
  ids <- which(keep)
  new_id <- integer(n); new_id[ids] <- seq_along(ids)
  nd <- nodes[ids, , drop = FALSE]; nd$id <- seq_along(ids); rownames(nd) <- NULL
  ed <- data.frame(from = new_id[ef], to = new_id[et])
  ed$length <- nd$age[ed$from] - nd$age[ed$to]
  indeg <- tabulate(ed$to, nbins = nrow(nd))
  ed$reticulate <- indeg[ed$to] >= 2
  net <- structure(list(nodes = nd, edges = ed, age = age, root = 1L), class = "bdrnet")
  net$reticulations <- bdr_retic_table(net)
  net
}

# Table of the reticulation nodes of a network.
#   type     "hybridization" (the node has one child, the hybrid) or "introgression" (no child);
#            decided by the shape of the network only
#   parent_1/parent_2   the two parent nodes (a reticulation has no direction)
#   child, child_label  the node below a hybridization (the label if it is a tip)
bdr_retic_table <- function(net) {
  nd <- net$nodes; ed <- net$edges; nn <- nrow(nd)
  indeg <- tabulate(ed$to, nbins = nn); outdeg <- tabulate(ed$from, nbins = nn)
  v <- which(indeg >= 2)
  out <- data.frame(node = v, age = nd$age[v],
                    type = ifelse(outdeg[v] == 0, "introgression", "hybridization"),
                    parent_1 = rep(NA_integer_, length(v)), parent_2 = rep(NA_integer_, length(v)),
                    child = rep(NA_integer_, length(v)), child_label = rep("", length(v)),
                    stringsAsFactors = FALSE)
  for (i in seq_along(v)) {
    ie <- which(ed$to == v[i])
    out$parent_1[i] <- ed$from[ie[1]]; out$parent_2[i] <- ed$from[ie[2]]
    ch <- ed$to[ed$from == v[i]]
    if (length(ch)) {
      out$child[i] <- ch[1]
      if (outdeg[ch[1]] == 0) out$child_label[i] <- nd$label[ch[1]]
    }
  }
  out <- out[order(-out$age), , drop = FALSE]; rownames(out) <- NULL
  out
}

# -----------------------------------------------------------------------
#' Simulation of the extended birth-death-reticulation model
#'
#' Forward-in-time (Gillespie) simulation of the extended
#' birth-death-reticulation model with diversity-dependent rates, in the style
#' of \code{DDD::dd_sim}. The model, rates and diversity-dependence are the same
#' as in \code{\link{bdr_loglik}}.
#'
#' @details The subdivisions (and the losses of subpopulations) are simulated but are not recorded
#'   in the networks: nobody sees a subpopulation until it takes part in a reticulation. A
#'   hybridization or an introgression joins the lineages of the two species that take part to the
#'   reticulation node at the age of the event, through \code{"attachment"} nodes with branches of
#'   length zero. In \code{tes}, the observed network, a species that takes part in a hybridization
#'   and has no extant descendants of its own after the event (a ghost parent) has a branch of
#'   positive length into the hybridization node instead, and an introgression is only seen if both
#'   species have extant descendants. This is the observation model of the likelihood
#'   (\code{\link{bdr_loglik}}), which integrates over the unobserved time between a subdivision and
#'   the reticulation.
#' @param pars Vector of 7 parameters, as in \code{\link{bdr_loglik}}:
#'   lambda0, lambda_s0, mu0, mu_s0, eta_h0, eta_i0, K.
#' @param age Crown age (\code{soc = 2}) or stem age (\code{soc = 1}).
#' @param soc 2 (default): start with two species at the crown age, as in
#'   \code{dd_sim}; 1: start with a single species at the stem age.
#' @param maxtries Maximum number of attempts to obtain a simulation in which
#'   the clade survives (for \code{soc = 2}: both crown lineages have extant
#'   descendants, as in \code{dd_sim}).
#' @return A list of class \code{bdrsim} with elements:
#'   \item{tes}{network of the extant species only (a \code{bdrnet}); its element
#'     \code{reticulations} is a table of its reticulation nodes (hybridizations have a child,
#'     introgressions have none; a reticulation has no direction)}
#'   \item{tas}{network of all species, including extinct ones (a \code{bdrnet})}
#'   \item{newick_tes, newick_tas}{the same networks in Extended Newick format}
#'   \item{L}{table of species: parents, mode of origin, birth and death ages
#'     (death age -1 for extant species, as in \code{dd_sim})}
#'   \item{events}{log of all events, in order of occurrence}
#'   \item{reticulations}{all hybridizations and introgressions, in terms of species:
#'     \code{age}, \code{type}, the two species involved (\code{parent_1}, \code{parent_2};
#'     the order has no meaning) and, for a hybridization, the new \code{hybrid} species; and
#'     whether the event is visible in \code{tes} and in \code{tas}. An introgression with a
#'     partner that has no extant descendants is not visible in \code{tes}.}
#'   \item{brts}{ages of the branching nodes of \code{tes}, decreasing}
#'   \item{rts}{ages of the reticulation nodes of \code{tes}, decreasing}
#' @author Rampal S. Etienne & Bart Haegeman
#' @seealso \code{\link{bdr_loglik}}, \code{\link{bdr_net2newick}},
#'   \code{\link{plot.bdrnet}}
#' @examples
#' set.seed(1)
#' sim <- bdr_sim(c(0.5, 1, 0.1, 0.1, 0.3, 0.1, 40), age = 6)
#' sim$newick_tes
#' plot(sim)
#' @export bdr_sim
bdr_sim <- function(pars, age, soc = 2, maxtries = 1e5) {
  if (length(pars) != 7 || any(is.na(pars)) || any(pars < 0)) {
    stop("pars must be 7 non-negative numbers: lambda0, lambda_s0, mu0, mu_s0, eta_h0, eta_i0, K")
  }
  if (!soc %in% c(1, 2)) stop("soc must be 1 (stem age) or 2 (crown age)")
  if (!is.numeric(age) || length(age) != 1 || age <= 0) stop("age must be a positive number")
  for (tr in seq_len(maxtries)) {
    g <- bdr_sim_once(pars, age, soc)
    if (is.null(g)) next
    tes <- bdr_make_net(g, age, extant_only = TRUE)
    rootdeg <- sum(tes$edges$from == tes$root)
    if (rootdeg < soc) next          # a crown lineage left no extant descendants
    tas <- bdr_make_net(g, age, extant_only = FALSE)
    out <- list(tes = tes, tas = tas,
                newick_tes = bdr_net2newick(tes), newick_tas = bdr_net2newick(tas),
                L = g$L, events = g$events,
                reticulations = bdr_species_reticulations(g, tes, tas),
                brts = bdr_node_ages(tes, "branching"),
                rts  = bdr_node_ages(tes, "reticulation"))
    class(out) <- "bdrsim"
    return(out)
  }
  stop("No simulation in which the clade survived was obtained in maxtries attempts")
}

# All hybridizations and introgressions of the simulation, in terms of species, and whether they
# are visible in the network of extant species (tes) and in the network of all species (tas).
bdr_species_reticulations <- function(g, tes, tas) {
  ev <- g$events; L <- g$L
  e <- ev[ev$event %in% c("hybridization", "introgression"), , drop = FALSE]
  nm <- function(x) ifelse(is.na(x), NA_character_, paste0("t", x))
  hybrid <- rep(NA_integer_, nrow(e))
  for (i in which(e$event == "hybridization")) {
    h <- L$species[L$origin == "hybridization" & L$birth_age == e$age[i]]
    if (length(h)) hybrid[i] <- h[1]
  }
  seen <- function(net) vapply(e$age, function(a) any(abs(net$reticulations$age - a) < 1e-10), NA)
  data.frame(age = e$age, type = e$event,
             parent_1 = nm(e$species1), parent_2 = nm(e$species2), hybrid = nm(hybrid),
             in_tes = if (nrow(e)) seen(tes) else logical(0),
             in_tas = if (nrow(e)) seen(tas) else logical(0),
             stringsAsFactors = FALSE)
}

# ages of branching (out-degree >= 2, attachment nodes excluded: they are not speciations) or
# reticulation (in-degree >= 2) nodes
bdr_node_ages <- function(net, which = c("branching", "reticulation")) {
  which <- match.arg(which)
  nn <- nrow(net$nodes)
  outdeg <- tabulate(net$edges$from, nbins = nn)
  indeg  <- tabulate(net$edges$to,   nbins = nn)
  sel <- if (which == "branching") outdeg >= 2 & net$nodes$type != "attachment" else indeg >= 2
  sort(net$nodes$age[sel], decreasing = TRUE)
}

#' @export
print.bdrnet <- function(x, ...) {
  nn <- nrow(x$nodes)
  indeg <- tabulate(x$edges$to, nbins = nn); outdeg <- tabulate(x$edges$from, nbins = nn)
  cat("Phylogenetic network:", sum(outdeg == 0 & x$nodes$type == "tip"), "extant tips,",
      sum(outdeg == 0 & x$nodes$type == "extinct"), "extinct tips,",
      sum(indeg >= 2), "reticulation nodes, age", x$age, "\n")
  invisible(x)
}

#' @export
print.bdrsim <- function(x, ...) {
  cat("bdr_sim result\n  extant species network (tes): "); print(x$tes)
  cat("  all species network (tas):    "); print(x$tas)
  r <- x$reticulations
  cat("  hybridizations:", sum(r$type == "hybridization"), " introgressions:", sum(r$type == "introgression"),
      " (see $reticulations)\n")
  invisible(x)
}
