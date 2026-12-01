# bdr_loglik_net.R
#
# Likelihood of a phylogenetic NETWORK (class bdrnet, e.g. sim$tes) under the birth-death-reticulation model of
# version 1.0.0 (main.tex).
#
# WHAT IS OBSERVED: THE GENEALOGY OF THE SAMPLED SUBPOPULATIONS
#   The lineages of the network are lineages of subpopulations.  At the present one subpopulation of every extant
#   species is sampled (the only one of a 0-species, one of the two, at random, of a 1-species).  The observed
#   network contains the lineages with sampled descendants and the events that connect them:
#     subdivision node       a node with one parent and two children (the node of a speciation is the time of the
#                            subdivision).  It is seen only if both new subpopulations have sampled descendants.
#     hybridization node     two parents (branches of POSITIVE length: the lineages of the two subpopulations that take
#                            part) and one child (the hybrid).
#     introgression          two attachment nodes, one on each of the lineages that take part, joined by branches of length
#                            ZERO to an introgression node without child.  The lineages go on.
#   Subdivisions with a partner that has no sampled descendants, losses of subpopulations, extinctions, hybridizations
#   whose hybrid has no sampled descendants and introgressions with a subpopulation that has no sampled
#   descendants are not seen.  The likelihood sums over all of them.
#
# THE STATE
#   Observed lineages are single lineages or members of a PAIR (the two lineages that start at a visible subdivision node).
#     single lineage   lone 0-species (digit 0), or a 1-species whose other subpopulation is not observed (digit 1)
#     pair             pending (the two lineages are the two subpopulations of one 1-species) or independent
#                      (after the completion of the speciation, loss of a subpopulation, or hybridization of a member)
#   TRACKED: entities that still have a node ahead; the digits of the entities are part of the state (mixed radix).
#   POOLED: lineages that go straight to a tip; only the numbers of lone lineages, pending pairs and 1-species with a hidden
#           partner are kept (exact, because the pooled lineages are exchangeable).
#   UNOBSERVED species n0, n1: without sampled descendants.
#   Details: bdr_state.R (the state), bdr_terms.R (the master equation between nodes), bdr_events.R (the nodes).
#
# AT THE PRESENT every observed lineage is a tip: lone, or with a hidden partner (the sampled subpopulation is the observed
# one with probability 1/2); a pending pair cannot be at the present.

# The methods to propagate the state between two nodes (argument `methode`):
#   "uniformization" (new in 1.0.16, the default) the right-hand side in C++ (bdr_odeint.cpp); the solution over the
#                interval is a sum of products of the matrix of the equation with the state, weighted with Poisson
#                probabilities (see BDR_integrate_unif in bdr_odeint.cpp).  No step size, no negative numbers; it needs
#                several times fewer evaluations of the right-hand side than the odeint steppers
#   "odeint::..." the right-hand side in C++ (bdr_odeint.cpp), solved with a stepper of Boost.odeint, as in
#                DDD: "odeint::runge_kutta_fehlberg78" (the default up to 1.0.15, as in DDD), "odeint::runge_kutta_cash_karp54",
#                "odeint::runge_kutta_dopri5", "odeint::bulirsch_stoer"
#   "lsoda"      deSolve::ode with the same right-hand side written in R
#   "analytical" matrix exponential of the generator matrix (a reference; slow for larger problems)
#   "scipy::..." (new in 1.0.15) the same arrays as a SciPy sparse matrix in Python, through the R package reticulate
#                (bdr_python.R, inst/python/bdr_scipy.py): "scipy::dop853" (scipy.integrate.solve_ivp, DOP853) and
#                "scipy::expm_multiply" (scipy.sparse.linalg.expm_multiply)
BDR_methods <- c("uniformization", "odeint::runge_kutta_fehlberg78", "odeint::runge_kutta_cash_karp54", "odeint::runge_kutta_dopri5",
                 "odeint::bulirsch_stoer", "lsoda", "analytical", "scipy::dop853", "scipy::expm_multiply")

# The methods that are computed in C++ (they can use rhs = "direct")
BDR_cpp_method <- function(methode) methode == "uniformization" || startsWith(methode, "odeint::")

# Generator matrix (dQ/dt = A Q); used with a matrix exponential (methode = "analytical")
BDR_generator <- function(rad, L, pars, nmax, dd_type = "population") {
  tt <- BDR_terms(rad, L, pars, nmax, dd_type); d <- tt$tb$d
  A <- matrix(0, d, d)
  A[cbind(1:d, 1:d)] <- tt$diag
  for (tm in tt$terms) {
    ok <- !is.na(tm$dst) & tm$coef > 0
    if (any(ok)) { ij <- cbind(tm$dst[ok], which(ok)); A[ij] <- A[ij] + tm$coef[ok] }
  }
  A
}

# Right-hand side of the ODE in the style of DDD::dd_loglik_rhs: no matrix.  Every term of the equation takes
# the SOURCE of each state (the destination state shifted back by the shift of the term; as
# xx[(2:(lx+1))-1] in DDD) and multiplies it by the coefficient at the source.  The indices of the sources
# and the coefficients are computed once; one evaluation of the right-hand side is a gather, a product and a
# row sum.  A state without a source in a term (outside the state space) has the index d + 1, which points to
# a zero that is appended to the state, and the coefficient 0.  The same vectors dg, S and C are used by the
# C++ version (bdr_odeint.cpp).
BDR_rhs_setup <- function(rad, L, pars, nmax, cpp = FALSE, dd_type = "population", py = FALSE) {
  tt <- BDR_terms(rad, L, pars, nmax, dd_type); d <- tt$tb$d
  nt <- length(tt$terms)
  S <- matrix(d + 1L, d, nt); C <- matrix(0, d, nt)
  for (i in seq_len(nt)) {
    tm <- tt$terms[[i]]
    ok <- which(!is.na(tm$dst) & tm$coef > 0)
    if (length(ok)) {
      S[cbind(tm$dst[ok], i)] <- ok
      C[cbind(tm$dst[ok], i)] <- tm$coef[ok]
    }
  }
  S <- as.vector(S); C <- as.vector(C); dg <- tt$diag
  list(d = d, dg = dg, S = S, C = C,
       ptr = if (cpp) BDR_rhs_create(dg, S, C) else NULL,
       pyop = if (py) BDR_py_operator(dg, S, C) else NULL,
       rhs = function(t, x, parms) {
         xx <- c(x, 0)
         list(dg * x + rowSums(matrix(C * xx[S], nrow = d)))
       })
}

# The direct right-hand side (rhs = "direct", new in 1.0.2, rewritten in 1.0.16): the same equation, evaluated without the
# tables S and C (see bdr_odeint.cpp).  Only the methods in C++ (uniformization and the odeint methods) can use it; for them it
# is the default since 1.0.16 (rhs = "auto").  BDR_state_dim() gives the number of states without building the state table.
BDR_rhs_setup_direct <- function(rad, L, pars, nmax, dd_type = "population") {
  list(d = BDR_state_dim(rad, L, nmax),
       ptr = BDR_rhs_direct_create(as.integer(rad), as.integer(L), as.integer(nmax), BDR_pars11(pars), dd_type == "species"))
}

# Propagate Q over a time dt.  op is a generator matrix (methode = "analytical") or the result of
# BDR_rhs_setup or BDR_rhs_setup_direct (other methods; for the methods "scipy::..." with py = TRUE).
# The uniformization uses rtol as the relative error that is allowed (atol is not used).
BDR_propagate <- function(Q, op, dt, atol = 1e-14, rtol = 1e-10, methode = "lsoda") {
  if (dt <= 0) return(Q)
  if (methode == "analytical") return(pmax(as.numeric(Matrix::expm(Matrix::Matrix(op * dt)) %*% Q), 0))
  if (methode == "uniformization") return(pmax(BDR_integrate_unif(op$ptr, Q, dt, rtol), 0))
  if (startsWith(methode, "odeint::")) return(pmax(BDR_integrate_odeint(op$ptr, Q, 0, dt, atol, rtol, methode), 0))
  if (startsWith(methode, "scipy::")) return(pmax(BDR_py_propagate(op$pyop, Q, dt, atol, rtol, methode), 0))
  y <- deSolve::ode(y = Q, times = c(0, dt), func = op$rhs, parms = NULL, method = "lsoda", atol = atol, rtol = rtol)
  pmax(as.numeric(y[2, -1]), 0)
}

# ---- network preparation --------------------------------------------------
# Reads the structure of the network: the nodes that are events (subdivisions, hybridizations, introgressions), in order
# of decreasing age, with the lineages (edges of the network) that every event consumes and produces.
#   D  subdivision node: consumes the edge into the node, produces the two edges out of it
#   H  hybridization node: consumes the two edges into it, produces the edge out of it
#   I  introgression node: for each of its two branches (of length zero) the host lineage is the edge into the attachment
#      node; it goes on as the other edge out of the attachment node (consumed[k] -> produced[k])
BDR_net_prepare <- function(net) {
  nd <- net$nodes; ed <- net$edges; nn <- nrow(nd)
  indeg <- tabulate(ed$to, nbins = nn); outdeg <- tabulate(ed$from, nbins = nn)
  root <- net$root
  if (indeg[root] != 0 || !(outdeg[root] %in% 1:2)) stop("The root must have no parent and one (stem) or two (crown) children")
  tips <- which(outdeg == 0 & indeg == 1)               # (an introgression node has two parents and no child)
  if (any(nd$age[tips] > 1e-8 * max(nd$age))) {
    stop("The network contains tips that are not at the present (extinct or unsampled lineages). Use the network of extant species, e.g. sim$tes.")
  }
  bad <- which(seq_len(nn) != root & !((indeg == 1 & outdeg == 2) | (indeg == 2 & outdeg == 1) |
                                       (indeg == 2 & outdeg == 0) | (indeg == 1 & outdeg == 0)))
  if (length(bad)) stop("Unsupported node degrees at node(s): ", paste(bad, collapse = ", "))
  ntip <- length(tips)
  len <- nd$age[ed$from] - nd$age[ed$to]               # branch lengths (in time)
  if (any(len < -1e-8 * max(nd$age))) stop("A branch has a negative length: the network is not time-scaled")
  zero <- len <= 1e-8 * max(nd$age)                    # a branch of length zero
  isintro <- indeg == 2 & outdeg == 0
  in_e  <- split(seq_len(nrow(ed)), factor(ed$to,   levels = seq_len(nn)))
  out_e <- split(seq_len(nrow(ed)), factor(ed$from, levels = seq_len(nn)))

  # a branch of length zero is allowed only from an attachment node to an introgression node
  badzero <- which(zero & !isintro[ed$to])
  if (length(badzero)) {
    stop("The branch from node ", ed$from[badzero[1]], " to node ", ed$to[badzero[1]], " has length zero but does not end in an ",
         "introgression node. In version 1.0.0 only the branches into an introgression node have length zero (an attachment); ",
         "the branches into a hybridization node are lineages of positive length.")
  }
  for (v in which(isintro)) {
    ie <- in_e[[v]]
    if (!all(zero[ie])) {
      stop("The introgression node ", v, " has a branch of positive length (", format(max(len[ie]), digits = 3),
           "). An introgression joins two lineages that both continue, at the age of the introgression, so both of its ",
           "branches must have length zero.")
    }
  }
  att <- which(zero); attnode <- ed$from[att]          # the attachment branches
  if (anyDuplicated(attnode)) {
    stop("Node ", attnode[anyDuplicated(attnode)], " has two branches of length zero to introgression nodes. A lineage can take part ",
         "in one introgression at a time.")
  }
  for (v in attnode) {
    if (!(indeg[v] == 1 && outdeg[v] == 2) || v == root) {
      stop("Node ", v, " is the parent of a branch of length zero to an introgression node, so it must be a node of a lineage ",
           "(one parent, two children): the lineage continues after the introgression.")
    }
  }
  # a lineage (branch of positive length) is tracked in the exact method if it has an event ahead: it does not end in a tip
  ebound <- !zero & !(indeg[ed$to] == 1 & outdeg[ed$to] == 0)

  # the events: subdivision nodes (not attachment nodes), hybridization and introgression nodes, in order of decreasing age
  ord <- order(-nd$age, seq_len(nn))
  ord <- ord[ord != root & !(indeg[ord] == 1 & outdeg[ord] == 0) & !(ord %in% attnode)]
  events <- lapply(ord, function(v) {
    if (indeg[v] == 1) {
      return(list(node = v, age = nd$age[v], type = "D", consumed = in_e[[v]], produced = out_e[[v]]))
    }
    ie <- in_e[[v]]
    if (outdeg[v] == 1) {
      return(list(node = v, age = nd$age[v], type = "H", consumed = ie, produced = out_e[[v]]))
    }
    cons <- integer(0); prod <- integer(0)
    for (e in ie) {                                    # introgression: the hosts
      u <- ed$from[e]; o <- out_e[[u]]
      cons <- c(cons, in_e[[u]]); prod <- c(prod, o[!zero[o]])
    }
    list(node = v, age = nd$age[v], type = "I", consumed = cons, produced = prod)
  })
  list(events = events, kinit = outdeg[root], init = out_e[[root]], ebound = ebound, S = ntip, age = nd$age[root],
       nattach = length(att))
}

# The structure of the tracked entities after an event, without the states (used to find the cost before the computation).
BDR_ents_step <- function(ents, ev, ebound) {
  find <- function(x) which(vapply(ents, function(e) x %in% e, TRUE))
  if (ev$type == "D") {
    i <- find(ev$consumed)
    if (length(ents[[i]]) == 1) ents <- ents[-i] else ents[[i]] <- setdiff(ents[[i]], ev$consumed)
    ents <- c(ents, list(ev$produced))
  } else if (ev$type == "H") {
    drop <- integer(0); ii <- vapply(ev$consumed, find, 1L); same <- ii[1] == ii[2]
    for (k in 1:2) {
      i <- ii[k]
      if (length(ents[[i]]) == 1 || same) drop <- c(drop, i) else ents[[i]] <- setdiff(ents[[i]], ev$consumed[k])
    }
    drop <- unique(drop); if (length(drop)) ents <- ents[-drop]
    ents <- c(ents, list(ev$produced))
  } else {
    for (k in 1:2) { i <- find(ev$consumed[k]); ents[[i]][match(ev$consumed[k], ents[[i]])] <- ev$produced[k] }
  }
  ents[vapply(ents, function(e) any(ebound[e]), TRUE)]
}

# The entities at the root: every lineage out of the root is a single entity (tracked if it has an event ahead)
BDR_init_ents <- function(prep) {
  ents <- lapply(prep$init, function(e) e)
  ents[vapply(ents, function(e) any(prep$ebound[e]), TRUE)]
}

# The largest number of configurations of the tracked entities (the product of the radices) over the whole computation
BDR_plan <- function(prep) {
  ents <- BDR_init_ents(prep)
  nconf <- function(ents) BDR_nconf(vapply(ents, function(e) if (length(e) == 1) 2L else 5L, 1L))
  mx <- nconf(ents)
  for (ev in prep$events) { ents <- BDR_ents_step(ents, ev, prep$ebound); mx <- max(mx, nconf(ents)) }
  list(max_conf = mx, max_tracked = ceiling(log2(mx)))
}

#' Log-likelihood of a network
#'
#' Internal workhorse of \code{\link{BDR_loglik}}.
#' @inheritParams BDR_loglik
#' @return The log-likelihood.
#' @keywords internal
BDR_loglik_net <- function(pars1, pars2, net, missnumspec = 0L, root_state = "all0", methode = BDR_methods[1],
                           lineage_types = "exact", dd_type = "population", rhs = "auto") {
  dd_type <- BDR_check_dd_type(dd_type)
  methode <- match.arg(methode, BDR_methods)
  rhs <- match.arg(rhs, c("auto", "direct", "tables"))
  if (rhs == "auto") rhs <- if (BDR_cpp_method(methode)) "direct" else "tables"
  if (startsWith(methode, "scipy::")) BDR_py_module()      # stops with a message if Python, NumPy or SciPy is not usable
  lineage_types <- match.arg(lineage_types, c("exact", "pooled"))
  nmax    <- as.integer(round(pars2[1]))
  verbose <- length(pars2) >= 3 && isTRUE(as.logical(pars2[3]))
  cond <- if (length(pars2) >= 2 && !is.na(pars2[2])) as.integer(pars2[2]) else 0L
  if (!cond %in% 0:2) stop("cond = ", cond, " is not implemented; use 0, 1 or 2")
  nmaxc <- if (length(pars2) >= 6 && !is.na(pars2[6])) as.integer(round(pars2[6])) else nmax   # nmax of the conditioning
  atol <- if (length(pars2) >= 4 && !is.na(pars2[4])) pars2[4] else 1e-14   # tolerances of the ODE solver
  rtol <- if (length(pars2) >= 5 && !is.na(pars2[5])) pars2[5] else 1e-10
  maxtrk <- if (length(pars2) >= 7 && !is.na(pars2[7])) as.integer(round(pars2[7])) else 10L   # cost limit (bits)
  if (!BDR_pars_ok(pars1)) return(-Inf)
  if (lineage_types == "pooled") stop("lineage_types = \"pooled\" is not available in this version")
  if (rhs == "direct" && !BDR_cpp_method(methode)) stop("rhs = \"direct\" needs methode = \"uniformization\" or one of the odeint methods (methode = \"odeint::...\")")
  prep <- BDR_net_prepare(net)
  plan <- BDR_plan(prep)
  if (plan$max_conf > 2^maxtrk) {
    stop("The exact likelihood needs to track ", plan$max_conf, " configurations of the types of the lineages at the same time (more than ",
         "2^max_tracked = ", 2^maxtrk, "; max_tracked = pars2[7]). Increase max_tracked.")
  }
  genv <- new.env()
  gen <- function(rad, L) {
    key <- paste(paste(rad, collapse = ""), L)
    if (is.null(genv[[key]])) genv[[key]] <- if (rhs == "direct") BDR_rhs_setup_direct(rad, L, pars1, nmax, dd_type) else
      if (methode == "analytical") BDR_generator(rad, L, pars1, nmax, dd_type) else
      BDR_rhs_setup(rad, L, pars1, nmax, cpp = BDR_cpp_method(methode), dd_type = dd_type,
                    py = startsWith(methode, "scipy::"))
    genv[[key]]
  }
  radof <- function(ents) vapply(ents, function(e) if (length(e) == 1) 2L else 5L, 1L)

  # initial state: the lineages at the root are single lineages, all 0-species ("all0"), or a uniform distribution of the
  # number of 1-species among them ("uniform"; the assignments with the same number are equally likely)
  ents <- BDR_init_ents(prep); kf0 <- prep$kinit
  L <- kf0 - length(ents); rad <- radof(ents)
  tb <- BDR_state_table(rad, L, nmax)
  Q <- numeric(tb$d)
  if (root_state == "all0") {
    Q[which(tb$n0 == 0 & tb$n1 == 0 & tb$code == 0 & tb$a0 == L & tb$q == 0)] <- 1
  } else {
    sel <- which(tb$n0 == 0 & tb$n1 == 0 & tb$q == 0)
    ones <- tb$Hp[sel]
    Q[sel] <- choose(L, tb$hs[sel]) / (choose(kf0, ones) * (kf0 + 1))
  }
  loglik <- 0; tprev <- prep$age

  for (ev in prep$events) {
    Q <- BDR_propagate(Q, gen(radof(ents), L), tprev - ev$age, atol, rtol, methode)
    res <- if (rhs == "direct") BDR_event_direct(ev, Q, ents, L, pars1, nmax, prep$ebound, dd_type) else
      BDR_event(ev, Q, ents, L, pars1, nmax, prep$ebound, dd_type)
    Q <- res$Q; ents <- res$ents; L <- res$L
    total <- sum(Q)
    if (!is.finite(total) || total <= 0) return(-Inf)
    loglik <- loglik + log(total)
    Q <- Q / total
    tprev <- ev$age
  }

  # present: no entity is tracked any more.  Every pooled lineage is a tip: a pending pair cannot be at the present, and a lineage
  # with a hidden partner is the sampled subpopulation with probability 1/2.  The unobserved species that are alive at the present
  # are the missing species (a 0-species or a 1-species).
  if (length(ents)) stop("internal error: tracked lineages at the present")
  Q <- BDR_propagate(Q, gen(integer(0), L), tprev, atol, rtol, methode)
  tb <- BDR_state_table(integer(0), L, nmax)
  sel <- tb$q == 0 & tb$n0 + tb$n1 == as.integer(missnumspec)
  p_final <- sum(Q[sel] * 0.5^tb$hs[sel])
  if (!is.finite(p_final) || p_final <= 0) return(-Inf)
  S <- prep$S; mm <- as.integer(missnumspec)
  ll <- loglik + log(p_final) - lgamma(S + mm + 1) + lgamma(S + 1) + lgamma(mm + 1)
  if (cond %in% 1:2) {
    # conditioning (see bdr_cond.R): divide by the probability of the conditioning event
    lnorm <- BDR_cond_logprob(pars1, prep$age, prep$kinit, S, mm, nmaxc, cond, root_state, atol, rtol, methode = methode,
                              dd_type = dd_type)
    if (!is.finite(lnorm)) return(-Inf)
    ll <- ll - lnorm
  }
  if (verbose) cat(sprintf("Parameters: %s  Loglikelihood: %f\n", paste(round(pars1, 5), collapse = " "), ll))
  as.numeric(ll)
}
