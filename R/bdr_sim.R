# bdr_sim.R
#
# Forward-in-time simulation of the birth-death-reticulation model of version 1.0.0 (main.tex), in the style of
# DDD::dd_sim.  The simulator follows the SUBPOPULATIONS, which are the lineages of the network, and the SPECIES,
# which are made of one subpopulation (0-species) or two (1-species).  It is written from the description of the
# model, independently of the likelihood.
#
# EVENTS (rates as in bdr_pars11 / bdr_rates_vec; dd_type = "population": N = number of subpopulations of all species and only the
# subdivision depends on N; dd_type = "species": N = number of species and the completion and the hybridization of two 1-species
# depend on N: the events that increase the number of species)
#   subdivision of a 0-species   lambda_s(N) = lambda_s0 max(0, 1 - N/K)   0 -> 1: the lineage of its
#                                subpopulation ends in a NODE and two new subpopulation lineages begin
#   loss of a subpopulation      mu_s per 1-species: one of the two lineages ends, 1 -> 0
#   completion of speciation     lambda per 1-species: the two subpopulations become two 0-species
#   extinction                   mu per species: all its subpopulation lineages end
#   hybridization of two species eta_h_ab per pair: a subpopulation of each parent (chosen at random if the parent is
#                                a 1-species) ends in a hybrid NODE, where the lineage of a new 0-species (the hybrid)
#                                begins.  A 0-species parent disappears; a 1-species parent continues as a 0-species
#                                with its other subpopulation.
#   introgression                eta_i_ab per pair: a subpopulation of each species (chosen at random for a
#                                1-species) takes part; the lineages go on; the types do not change.  In the graph:
#                                an attachment node on each of the two lineages, joined to an introgression node
#                                (a node without child) by branches of length zero.
#
# THE OBSERVED NETWORK.  At the present one subpopulation of every extant species is sampled (the only one of a
# 0-species; one of the two, chosen at random, of a 1-species).  The observed network (tes) is the genealogy of the
# sampled lineages: the lineages with sampled descendants.  Hence the subdivision of a species is a node of the
# observed network if and only if both new subpopulations have sampled descendants; a hybridization is seen if
# the hybrid has sampled descendants (the parent lineages then have positive length); an introgression is seen if
# both lineages that take part have sampled descendants.

# -----------------------------------------------------------------------
# One forward simulation; returns the complete (unpruned) graph
# -----------------------------------------------------------------------
bdr_sim_once <- function(pars, age, soc, dd_type = "population") {
  pars <- bdr_pars11(pars)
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

  # subpopulations (the lineages): the node at which the current edge of the lineage starts
  sub_cur <- integer(0); sub_alive <- logical(0)
  new_sub <- function(cur) {
    sub_cur   <<- c(sub_cur, cur)
    sub_alive <<- c(sub_alive, TRUE)
    length(sub_cur)
  }
  # species: the subpopulations of a species (one or two), and the table of species
  sp_subs <- list(); sp_alive <- logical(0); sp_div <- numeric(0)   # sp_div: age of the subdivision of a 1-species
  Lp1 <- integer(0); Lp2 <- integer(0); Lorigin <- character(0); Lbirth <- numeric(0); Ldeath <- numeric(0)
  new_species <- function(subs, parent1, parent2, origin, birth_age) {
    sp_subs  <<- c(sp_subs, list(subs)); sp_alive <<- c(sp_alive, TRUE); sp_div <<- c(sp_div, NA_real_)
    Lp1 <<- c(Lp1, parent1); Lp2 <<- c(Lp2, parent2); Lorigin <<- c(Lorigin, origin)
    Lbirth <<- c(Lbirth, birth_age); Ldeath <<- c(Ldeath, -1)
    length(sp_subs)
  }
  ev_age <- numeric(0); ev_type <- character(0); ev_sp1 <- integer(0); ev_sp2 <- integer(0)
  log_event <- function(a, type, s1, s2 = NA_integer_) {
    ev_age <<- c(ev_age, a); ev_type <<- c(ev_type, type)
    ev_sp1 <<- c(ev_sp1, s1); ev_sp2  <<- c(ev_sp2, s2)
  }
  retic <- list()                      # the reticulations in terms of species
  pick <- function(v) v[sample.int(length(v), 1)]   # safe also when length(v) == 1
  # a lineage ends at a node of the given type (extinction, loss of a subpopulation)
  end_lineage <- function(x, a, type, label) {
    u <- new_node(a, type, label)
    add_edge(sub_cur[x], u)
    sub_alive[x] <<- FALSE
    u
  }
  # an attachment node on the lineage x at age a: the lineage goes on through it
  add_attachment <- function(x, a) {
    u <- new_node(a, "attachment")
    add_edge(sub_cur[x], u); sub_cur[x] <<- u
    u
  }
  nsub <- function(s) length(sp_subs[[s]])
  # the species that takes part with a subpopulation: the only one of a 0-species, one of the two (at random) of a 1-species
  participant <- function(s) pick(sp_subs[[s]])
  # the species after one of its subpopulations took part in a hybridization: a 1-species continues as a 0-species
  # with the other subpopulation, a 0-species disappears
  after_hybridization <- function(s, x, a) {
    if (nsub(s) == 2) {
      sp_subs[[s]] <<- setdiff(sp_subs[[s]], x); sp_div[s] <<- NA_real_
    } else {
      sp_alive[s] <<- FALSE; Ldeath[s] <<- a
    }
  }

  root <- new_node(age, "root")
  for (k in seq_len(soc)) new_species(new_sub(root), NA_integer_, NA_integer_, "crown", age)

  t <- 0
  repeat {
    alive <- which(sp_alive)
    if (length(alive) == 0) return(NULL)               # complete extinction
    two <- alive[vapply(alive, nsub, 1L) == 2L]; one <- setdiff(alive, two)
    n0 <- length(one); n1 <- length(two)
    N <- bdr_dd_count(dd_type, n0, n1)                    # subpopulations ("population") or species ("species")
    r <- bdr_rates(pars, N, dd_type)
    rates <- c(subd  = r$ls  * n0,
               loss  = r$mus * n1,
               compl = r$lam * n1,
               ext   = r$mu  * (n0 + n1),
               h00   = r$eh00 * n0 * (n0 - 1) / 2, h01 = r$eh01 * n0 * n1, h11 = r$eh11 * n1 * (n1 - 1) / 2,
               i00   = r$ei00 * n0 * (n0 - 1) / 2, i01 = r$ei01 * n0 * n1, i11 = r$ei11 * n1 * (n1 - 1) / 2)
    R <- sum(rates)
    if (R <= 0) break
    t <- t + stats::rexp(1, R)
    if (t > age) break
    ev <- names(rates)[sample.int(length(rates), 1, prob = rates)]
    a  <- age - t                                       # age (time before present) of the event

    if (ev == "subd") {                                 # ---- subdivision: a node, and two new subpopulations
      s <- pick(one); x <- sp_subs[[s]]
      u <- new_node(a, "subdivision")
      add_edge(sub_cur[x], u); sub_alive[x] <- FALSE
      sp_subs[[s]] <- c(new_sub(u), new_sub(u)); sp_div[s] <- a
      log_event(a, "subdivision", s)

    } else if (ev == "loss") {                          # ---- loss of one subpopulation
      s <- pick(two); x <- pick(sp_subs[[s]])
      end_lineage(x, a, "extinct", paste0("x", x))
      sp_subs[[s]] <- setdiff(sp_subs[[s]], x); sp_div[s] <- NA_real_
      log_event(a, "loss", s)

    } else if (ev == "compl") {                         # ---- completion of speciation: two 0-species; the divergence
      s <- pick(two)                                    #      age is the age of the subdivision
      x <- sp_subs[[s]]
      d <- new_species(x[2], s, NA_integer_, "speciation", sp_div[s])
      sp_subs[[s]] <- x[1]; sp_div[s] <- NA_real_
      log_event(a, "speciation", s, d)

    } else if (ev == "ext") {                           # ---- extinction of a species (all its subpopulations)
      s <- pick(alive)
      for (x in sp_subs[[s]]) end_lineage(x, a, "extinct", paste0("t", s))
      sp_alive[s] <- FALSE; Ldeath[s] <- a
      log_event(a, "extinction", s)

    } else if (substr(ev, 1, 1) == "h" || substr(ev, 1, 1) == "i") {   # ---- reticulations
      kind <- substr(ev, 2, 3)
      if (kind == "00") { ab <- sample(one, 2) } else if (kind == "11") { ab <- sample(two, 2) } else { ab <- c(pick(one), pick(two)) }
      A <- ab[1]; B <- ab[2]
      xA <- participant(A); xB <- participant(B)        # the subpopulations that take part
      if (substr(ev, 1, 1) == "h") {                    # hybridization: both lineages end in the hybrid node
        h <- new_node(a, "hybridization")
        add_edge(sub_cur[xA], h); add_edge(sub_cur[xB], h)
        sub_alive[c(xA, xB)] <- FALSE
        H <- new_species(new_sub(h), A, B, "hybridization", a)
        after_hybridization(A, xA, a); after_hybridization(B, xB, a)
        log_event(a, "hybridization", A, B)
        retic[[length(retic) + 1]] <- list(age = a, type = "hybridization", A = A, B = B, hybrid = H)
      } else {                                          # introgression: two attachments and an introgression node
        uA <- add_attachment(xA, a); uB <- add_attachment(xB, a)
        u <- new_node(a, "introgression")
        add_edge(uA, u); add_edge(uB, u)
        log_event(a, "introgression", A, B)
        retic[[length(retic) + 1]] <- list(age = a, type = "introgression", A = A, B = B, hybrid = NA_integer_)
      }
    }
  }

  # ---- the present: one tip per extant species, on a sampled subpopulation (chosen at random for a 1-species)
  for (s in which(sp_alive)) {
    x <- sp_subs[[s]]
    keep <- pick(x)
    u <- new_node(0, "tip", paste0("t", s)); add_edge(sub_cur[keep], u)
    for (y in setdiff(x, keep)) {                       # the other subpopulation is not sampled
      w <- new_node(0, "unsampled", paste0("u", y)); add_edge(sub_cur[y], w)
    }
  }
  list(
    nodes  = data.frame(id = seq_along(node_age), age = node_age,
                        type = node_type, label = node_label,
                        stringsAsFactors = FALSE),
    edges  = data.frame(from = edge_from, to = edge_to),
    L      = data.frame(species = seq_along(sp_subs), parent1 = Lp1, parent2 = Lp2,
                        origin = Lorigin, birth_age = Lbirth, death_age = Ldeath,
                        stringsAsFactors = FALSE),
    events = data.frame(age = ev_age, event = ev_type, species1 = ev_sp1,
                        species2 = ev_sp2, stringsAsFactors = FALSE),
    retic  = retic,
    n_extant = sum(sp_alive)
  )
}


# -----------------------------------------------------------------------
# Graph -> network: optional pruning of lineages without sampled descendants, suppression of
# nodes with one parent and one child, computation of branch lengths.
# Node ids are topologically ordered (from < to) by construction.
# In the observed network a subdivision node is kept only if both of its lineages have sampled descendants (otherwise it has
# one parent and one child and is suppressed); an introgression is kept only if both attachments are kept.
# -----------------------------------------------------------------------
bdr_make_net <- function(g, age, extant_only) {
  nodes <- g$nodes; ef <- g$edges$from; et <- g$edges$to
  n <- nrow(nodes)
  keep <- rep(TRUE, n)
  if (extant_only) {
    # a node is observed if it has descendants that are sampled; the branches into an introgression node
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
#' Simulation of the birth-death-reticulation model
#'
#' Forward-in-time (Gillespie) simulation of the birth-death-reticulation model of version 1.0.x, in the style
#' of \code{DDD::dd_sim}. The model, the rates and the diversity-dependence (\code{dd_type}) are the same as in
#' \code{\link{bdr_loglik}}.
#'
#' @details The simulation follows the subpopulations, which are the lineages of the network, and the species, which
#'   consist of one subpopulation (0-species) or two (1-species). A subdivision of a 0-species is a node of the
#'   genealogy of subpopulations; the two new subpopulations are one species until the speciation is completed
#'   (rate \code{lambda}); the divergence time of the two new species is the time of the subdivision. A
#'   hybridization ends a lineage of each of the two parents in a hybrid node, below which the lineage of the
#'   hybrid begins; the branches into the hybrid node have positive length. An introgression leaves the lineages
#'   as they are and joins two of them by a branch of length zero to an introgression node (a node
#'   without child), through two nodes of type \code{"attachment"}.
#'
#'   At the present one subpopulation of every extant species is sampled (the only one of a 0-species, one of
#'   the two, chosen at random, of a 1-species). The network of the extant species (\code{tes}) is the genealogy of the
#'   sampled lineages: a subdivision is a node if both new subpopulations have sampled descendants, a hybridization
#'   is seen if the hybrid has sampled descendants, and an introgression is seen if both lineages that take part
#'   have sampled descendants. This is the observation model of the likelihood (\code{\link{bdr_loglik}}).
#' @param pars Vector of 7 or 11 parameters, as in \code{\link{bdr_loglik}}: lambda, lambda_s0, mu, mu_s,
#'   eta_h, eta_i, K and, optionally, the four other reticulation rates. With 7 parameters, all hybridization
#'   rates are equal and all introgression rates are equal.
#' @param age Crown age (\code{soc = 2}) or stem age (\code{soc = 1}).
#' @param soc 2 (default): start with two species at the crown age, as in
#'   \code{dd_sim}; 1: start with a single species at the stem age.
#' @param dd_type The type of diversity dependence: \code{"population"} (default; the number of subpopulations decreases the
#'   subdivision rate, as in versions 1.0.0 and 1.0.1) or \code{"species"} (the number of species decreases the completion rate and
#'   the rate of the hybridization of two 1-species); see \code{\link{bdr_loglik}}.
#' @param maxtries Maximum number of attempts to obtain a simulation in which
#'   the clade survives (for \code{soc = 2}: both crown lineages have extant
#'   descendants, as in \code{dd_sim}).
#' @return A list of class \code{bdrsim} with elements:
#'   \item{tes}{network of the extant species only (a \code{bdrnet}); its element
#'     \code{reticulations} is a table of its reticulation nodes (hybridizations have a child,
#'     introgressions have none; a reticulation has no direction)}
#'   \item{tas}{network of all lineages, including extinct and unsampled ones (a \code{bdrnet})}
#'   \item{newick_tes, newick_tas}{the same networks in Extended Newick format}
#'   \item{L}{table of species: parents, mode of origin, birth and death ages
#'     (death age -1 for extant species, as in \code{dd_sim}); the birth age of a species that originates in a speciation is the
#'     age of the subdivision}
#'   \item{events}{log of all events, in order of occurrence}
#'   \item{reticulations}{all hybridizations and introgressions, in terms of species:
#'     \code{age}, \code{type}, the two species involved (\code{parent_1}, \code{parent_2};
#'     the order has no meaning) and, for a hybridization, the new \code{hybrid} species; and
#'     whether the event is visible in \code{tes} and in \code{tas}.}
#'   \item{brts}{ages of the branching nodes of \code{tes}, decreasing}
#'   \item{rts}{ages of the reticulation nodes of \code{tes}, decreasing}
#'   \item{dd_type}{the type of diversity dependence that was used}
#' @author Rampal S. Etienne & Bart Haegeman
#' @seealso \code{\link{bdr_loglik}}, \code{\link{bdr_net2newick}},
#'   \code{\link{plot.bdrnet}}
#' @examples
#' set.seed(1)
#' sim <- bdr_sim(c(0.5, 1, 0.1, 0.1, 0.3, 0.1, 40), age = 6)
#' sim$newick_tes
#' plot(sim)
#' @export bdr_sim
bdr_sim <- function(pars, age, soc = 2, maxtries = 1e5, dd_type = bdr_dd_types) {
  dd_type <- match.arg(dd_type)
  if (!bdr_pars_ok(pars)) {
    stop("pars must be 7 or 11 non-negative numbers (K > 0): lambda, lambda_s0, mu, mu_s, eta_h, eta_i, K and, optionally, eta_h_01, eta_h_00, eta_i_01, eta_i_00")
  }
  if (!soc %in% c(1, 2)) stop("soc must be 1 (stem age) or 2 (crown age)")
  if (!is.numeric(age) || length(age) != 1 || age <= 0) stop("age must be a positive number")
  for (tr in seq_len(maxtries)) {
    g <- bdr_sim_once(pars, age, soc, dd_type)
    if (is.null(g)) next
    tes <- bdr_make_net(g, age, extant_only = TRUE)
    rootdeg <- sum(tes$edges$from == tes$root)
    if (rootdeg < soc) next          # a crown lineage left no sampled descendants
    tas <- bdr_make_net(g, age, extant_only = FALSE)
    out <- list(tes = tes, tas = tas,
                newick_tes = bdr_net2newick(tes), newick_tas = bdr_net2newick(tas),
                L = g$L, events = g$events,
                reticulations = bdr_species_reticulations(g, tes, tas),
                brts = bdr_node_ages(tes, "branching"),
                rts  = bdr_node_ages(tes, "reticulation"), dd_type = dd_type)
    class(out) <- "bdrsim"
    return(out)
  }
  stop("No simulation in which the clade survived was obtained in maxtries attempts")
}

# All hybridizations and introgressions of the simulation, in terms of species, and whether they
# are visible in the network of extant species (tes) and in the network of all lineages (tas).
bdr_species_reticulations <- function(g, tes, tas) {
  rl <- g$retic
  nm <- function(x) ifelse(is.na(x), NA_character_, paste0("t", x))
  e <- data.frame(age = vapply(rl, function(z) z$age, 1), type = vapply(rl, function(z) z$type, ""),
                  A = vapply(rl, function(z) as.integer(z$A), 1L), B = vapply(rl, function(z) as.integer(z$B), 1L),
                  hybrid = vapply(rl, function(z) as.integer(z$hybrid), 1L), stringsAsFactors = FALSE)
  seen <- function(net) vapply(e$age, function(a) any(abs(net$reticulations$age - a) < 1e-10), NA)
  data.frame(age = e$age, type = e$type,
             parent_1 = nm(e$A), parent_2 = nm(e$B), hybrid = nm(e$hybrid),
             in_tes = if (nrow(e)) seen(tes) else logical(0),
             in_tas = if (nrow(e)) seen(tas) else logical(0),
             stringsAsFactors = FALSE)
}

# ages of branching (out-degree >= 2, attachment nodes excluded: they are not subdivisions) or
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
  cat("  all lineages network (tas):   "); print(x$tas)
  r <- x$reticulations
  cat("  hybridizations:", sum(r$type == "hybridization"), " introgressions:", sum(r$type == "introgression"),
      " (see $reticulations)\n")
  invisible(x)
}
