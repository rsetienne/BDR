# bdr_loglik_net.R
#
# Likelihood of a phylogenetic NETWORK (class bdrnet, e.g. sim$tes) under the
# extended birth-death-reticulation model.
#
# WHAT IS OBSERVED: THE RECONSTRUCTED NETWORK
#   Only the lineages with extant descendants, and the events that connect them, are seen.
#   Subdivisions are never seen.  A subpopulation is not a lineage of the network until it
#   founds a new species, and when a reticulation uses a subpopulation, the time between the
#   subdivision and the reticulation is unknown.  A reticulation is therefore placed in the
#   network at ITS OWN AGE, on the lineages of the species that take part in it:
#     attachment    the species continues after the reticulation (it has extant descendants
#                   of its own).  The network has a node of type "attachment" on the lineage
#                   at the age of the reticulation, with a branch of length ZERO to the
#                   reticulation node.  The node is not an event: the lineage goes on.
#     ghost parent  the species has no extant descendants after the reticulation, apart from
#                   a hybrid.  The lineage ends at the reticulation node: its branch into the
#                   node has a POSITIVE length (it starts at the node where the lineage
#                   began).
#   A branching node without a zero-length branch to a reticulation node is a speciation.
#   An introgression leaves no new species.  It is seen only when both species continue, so
#   both of its branches are attachments.  An introgression with a ghost parent leaves no
#   trace in the network.  The reticulation has no direction.
#
# WAITING TIMES.  Because the subdivision is not seen, the likelihood integrates over every
#   possible time between the subdivision and the reticulation.  This is done by the dynamics
#   between the nodes: the probability that a lineage is a 1-species (has a subpopulation) at
#   the age of the reticulation follows from the master equation, which contains the rate of
#   subdivision, the rate of loss of the subpopulation, and the rates of all reticulations
#   that did not happen.  The waiting time belongs to a LINEAGE: it is the time since the
#   lineage began (or since it took part in a reticulation, after which it is a 0-species),
#   so a young lineage has had little time to subdivide, and an old lineage a long time.  A
#   long wait corresponds to a small reticulation rate: the subdivision was early, and the
#   lineage has been a 1-species for a long time without a reticulation.
#
# STATE  (lineage_types = "exact", the default)
#   The free lineages are the branches of the network that cross the present time.  They
#   are of two kinds.
#     tracked  the lineages that still have an event ahead: their branch ends at a node
#              (a speciation, an attachment or a reticulation).  The type of every tracked
#              lineage (0- or 1-species) is part of the state: a mask of m bits.
#     pooled   the lineages that go straight to a tip.  No event will ever ask for the type
#              of one of them, so only the number of 0-species among the p pooled lineages
#              is kept (a0).  This is exact, because all rates are symmetric in the pooled
#              lineages.
#   In addition there are the unobserved species n0 and n1 (without extant descendants, or
#   not sampled), as in main.tex.  State = (mask, a0, n0, n1).  Between nodes the dynamics
#   are the master equation of main.tex, in which the observed-lineage events involve the free
#   lineages only.  The size of the state space is 2^m (p + 1) (nmax + 1) (nmax + 2) / 2.
#
# STATE  (lineage_types = "pooled", an approximation)
#   No lineage is tracked: all free lineages are pooled and are treated as exchangeable.  The
#   probability that a specific free lineage is a 1-species is then a1/p, the probability that
#   two specific lineages are both 1-species is a1 (a1 - 1) / (p (p - 1)), where a1 = p - a0.
#   This is exact only when the lineages really are exchangeable (for example when at most two
#   lineages are alive), and it ignores that the waiting time belongs to a lineage.  It is
#   polynomial in the number of lineages, while the exact method is exponential in the number
#   of tracked lineages.
#
# HIDDEN HYBRIDIZATIONS: the coefficients of the two hidden-hybridization terms in which an
#   observed lineage takes part (free 1-lineage x unobserved 1-species, and two free
#   1-lineages) are 1, not the factors 2 and 3 of main.tex.  The factor 2 of the speciation
#   terms arises because the observed lineage can continue via the parent or via the
#   daughter, which gives the same observed network.  For a hybridization the lineage
#   continuing via the hybrid would give a visible reticulation, so there is no such second
#   history.  This was verified against simulations (test-hidden-events.R).
#
# NODE TRANSITIONS (rate factors for ONE SPECIFIC lineage or pair, as in DDD where a node
#   contributes lambda(N), not k lambda(N)); N is the number of species just before the node
#   speciation (S)               lambda(N)  the parent lineage is of any type; afterwards the
#                                           parent and the daughter are both 0-species
#                                           (a 1-species parent becomes a 0-species and its
#                                           subpopulation becomes the daughter)
#   hybridization, two attachments (HAA)
#                                eta_h(N)   both hosts must be 1-species; they continue as
#                                           0-species, the hybrid is a new 0-species
#   hybridization, one attachment and one ghost parent (HAG)
#                                eta_h(N)   both parents must be 1-species; the attached host
#                                           continues, the ghost host becomes an unobserved
#                                           0-species
#   hybridization, two ghost parents (HGG)
#                                eta_h(N)   both parents must be 1-species and become
#                                           unobserved 0-species
#   introgression, two attachments (G)
#                                eta_i(N)   both hosts must be 1-species; they continue as
#                                           0-species, no species is created

.bdr_cache <- new.env()

# The table of the states for m tracked lineages and p pooled lineages: for every state the mask, a0, n0 and n1,
# the bits of the mask, and the number of tracked 1-species.
bdr_state_table <- function(m, p, nmax) {
  key <- paste(m, p, nmax)
  tb <- .bdr_cache[[key]]
  if (is.null(tb)) {
    pairs <- do.call(rbind, lapply(0:nmax, function(n0) cbind(n0, 0:(nmax - n0))))
    np <- nrow(pairs); nm <- 2^m; reps <- nm * (p + 1)
    mask <- as.integer(rep(rep(0:(nm - 1), each = np), times = p + 1))
    bits <- lapply(seq_len(m), function(i) bitwAnd(bitwShiftR(mask, i - 1L), 1L))
    tb <- list(mask = mask, a0 = rep(0:p, each = np * nm), n0 = rep(pairs[, 1], times = reps),
               n1 = rep(pairs[, 2], times = reps), bits = bits,
               ot = if (m > 0) Reduce(`+`, bits) else integer(length(mask)), d = np * reps)
    assign(key, tb, envir = .bdr_cache)
  }
  tb
}

bdr_rates_vec <- function(pars, N) {
  f <- pmax(0, 1 - N / pars[7])
  list(lambda = pars[1] * f, lambdas = pars[2] * f,
       mu = rep(pars[3], length(N)), mus = rep(pars[4], length(N)),
       etah = pars[5] * f, etai = rep(pars[6], length(N)))
}

# The terms of the master equation for m tracked and p pooled lineages.
# Returns the diagonal (loss) terms and a list of gain terms.  Every gain term has the coefficient of the SOURCE
# state (`coef`) and the index of the destination state (`dst`, NA if the transition is not possible from that
# source).  Every term maps different sources to different destinations.  The gain terms are
#   14 terms for the unobserved species and the pooled lineages (the terms of main.tex),
#    7 terms for every tracked lineage i (speciation, subdivision, loss of the subpopulation, hybridization or
#      introgression with an unobserved 1-species, hybridization with a pooled 1-lineage),
#    1 term for every pair of tracked lineages (hybridization with a hidden hybrid).
# Reticulations between observed lineages with a visible result are not terms: they appear only in the diagonal
# (the history is killed), because a visible reticulation must be a node of the network.
# Both the matrix form (bdr_generator) and the gather form (bdr_rhs_setup) use this list.
bdr_terms <- function(m, p, pars, nmax) {
  tb <- bdr_state_table(m, p, nmax)
  mask <- tb$mask; a0 <- tb$a0; n0 <- tb$n0; n1 <- tb$n1; a1 <- p - a0
  N <- m + p + n0 + n1
  r <- bdr_rates_vec(pars, N)
  O <- tb$ot + a1 + n1                         # all 1-species: tracked, pooled and unobserved
  Z <- (m - tb$ot) + a0 + n0                   # all 0-species
  diag <- -(r$lambda * N + r$lambdas * Z + r$mu * N + r$mus * O + (r$etah + r$etai) * O * (O - 1) / 2)
  terms <- list()
  add <- function(coef, dn0 = 0, dn1 = 0, da0 = 0, set = 0L, clear = 0L, cond = NULL) {
    mk <- if (set != 0L || clear != 0L) bitwOr(bitwAnd(mask, bitwNot(clear)), set) else mask
    dst <- bdr_idx(mk, a0 + da0, n0 + dn0, n1 + dn1, m, p, nmax)
    if (!is.null(cond)) { dst[!cond] <- NA }
    terms[[length(terms) + 1]] <<- list(coef = coef, dst = dst)
  }
  # unobserved species and pooled lineages (a0 pooled 0-species, a1 pooled 1-species)
  add((n0 + 2 * a0) * r$lambda, dn0 = 1)                  # speciation in n0 or a pooled 0-lineage
  add(n1 * r$lambda, dn0 = 2, dn1 = -1)                   # speciation in n1
  add(2 * a1 * r$lambda, dn0 = 1, da0 = 1)                # speciation in a pooled 1-lineage
  add(n0 * r$lambdas, dn0 = -1, dn1 = 1)                  # subdivision of n0
  add(a0 * r$lambdas, da0 = -1)                           # subdivision of a pooled 0-lineage
  add(n0 * r$mu, dn0 = -1)                                # extinction of n0
  add(n1 * r$mu, dn1 = -1)                                # extinction of n1
  add(n1 * r$mus, dn0 = 1, dn1 = -1)                      # subpopulation extinction in n1
  add(a1 * r$mus, da0 = 1)                                # subpopulation extinction, pooled 1-lineage
  add(n1 * (n1 - 1) / 2 * r$etah, dn0 = 3, dn1 = -2)      # hybridization of two n1
  add(a1 * n1 * r$etah, dn0 = 2, dn1 = -1, da0 = 1)       # hybridization pooled 1-lineage x unobserved n1 (hidden hybrid)
  add(n1 * (n1 - 1) / 2 * r$etai, dn0 = 2, dn1 = -2)      # introgression of two unobserved 1-species
  add(a1 * n1 * r$etai, dn0 = 1, dn1 = -1, da0 = 1)       # introgression pooled 1-lineage x unobserved 1-species
  add(a1 * (a1 - 1) / 2 * r$etah, dn0 = 1, da0 = 2)       # hybridization of two pooled 1-lineages (hidden hybrid)
  # tracked lineages
  for (i in seq_len(m)) {
    b <- tb$bits[[i]]; bi <- bitwShiftL(1L, i - 1L)
    add(2 * r$lambda, dn0 = 1, cond = b == 0L)                       # speciation, 0-lineage (the daughter is unobserved)
    add(2 * r$lambda, dn0 = 1, clear = bi, cond = b == 1L)           # speciation, 1-lineage: becomes a 0-species
    add(r$lambdas, set = bi, cond = b == 0L)                         # subdivision
    add(r$mus, clear = bi, cond = b == 1L)                           # loss of the subpopulation
    add(n1 * r$etah, dn0 = 2, dn1 = -1, clear = bi, cond = b == 1L)  # hybridization with an unobserved 1-species
    add(n1 * r$etai, dn0 = 1, dn1 = -1, clear = bi, cond = b == 1L)  # introgression with an unobserved 1-species
    add(a1 * r$etah, dn0 = 1, da0 = 1, clear = bi, cond = b == 1L)   # hybridization with a pooled 1-lineage (hidden hybrid)
  }
  if (m >= 2) for (i in 1:(m - 1)) for (j in (i + 1):m) {            # hybridization of two tracked lineages (hidden hybrid)
    add(r$etah, dn0 = 1, clear = bitwOr(bitwShiftL(1L, i - 1L), bitwShiftL(1L, j - 1L)),
        cond = tb$bits[[i]] == 1L & tb$bits[[j]] == 1L)
  }
  list(tb = tb, diag = diag, terms = terms)
}

# Generator matrix (dQ/dt = A Q); used with a matrix exponential (methode = "analytical")
bdr_generator <- function(m, p, pars, nmax) {
  tt <- bdr_terms(m, p, pars, nmax); d <- tt$tb$d
  A <- matrix(0, d, d)
  A[cbind(1:d, 1:d)] <- tt$diag
  for (tm in tt$terms) {
    ok <- !is.na(tm$dst) & tm$coef > 0
    if (any(ok)) { ij <- cbind(tm$dst[ok], which(ok)); A[ij] <- A[ij] + tm$coef[ok] }
  }
  A
}

# The methods to propagate the state between two nodes (argument `methode`):
#   "odeint::..." the right-hand side in C++ (bdr_odeint.cpp), solved with a stepper of Boost.odeint, as in
#                DDD: "odeint::runge_kutta_fehlberg78" (the default, as in DDD), "odeint::runge_kutta_cash_karp54",
#                "odeint::runge_kutta_dopri5", "odeint::bulirsch_stoer"
#   "lsoda"      deSolve::ode with the same right-hand side written in R
#   "analytical" matrix exponential of the generator matrix (a reference; slow for larger problems)
bdr_methods <- c("odeint::runge_kutta_fehlberg78", "odeint::runge_kutta_cash_karp54", "odeint::runge_kutta_dopri5",
                 "odeint::bulirsch_stoer", "lsoda", "analytical")

# Right-hand side of the ODE in the style of DDD::dd_loglik_rhs: no matrix.  Every term of the equation takes
# the SOURCE of each state (the destination state shifted back by the shift of the term; as
# xx[(2:(lx+1))-1] in DDD) and multiplies it by the coefficient at the source.  The indices of the sources
# and the coefficients are computed once; one evaluation of the right-hand side is a gather, a product and a
# row sum.  A state without a source in a term (outside the state space) has the index d + 1, which points to
# a zero that is appended to the state, and the coefficient 0.  The same vectors dg, S and C are used by the
# C++ version (bdr_odeint.cpp).
bdr_rhs_setup <- function(m, p, pars, nmax, cpp = FALSE) {
  tt <- bdr_terms(m, p, pars, nmax); d <- tt$tb$d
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
       ptr = if (cpp) bdr_rhs_create(dg, S, C) else NULL,
       rhs = function(t, x, parms) {
         xx <- c(x, 0)
         list(dg * x + rowSums(matrix(C * xx[S], nrow = d)))
       })
}

# Propagate Q over a time dt.  op is a generator matrix (methode = "analytical") or the result of
# bdr_rhs_setup (other methods).
bdr_propagate <- function(Q, op, dt, atol = 1e-14, rtol = 1e-10, methode = "lsoda") {
  if (dt <= 0) return(Q)
  if (methode == "analytical") return(pmax(as.numeric(Matrix::expm(Matrix::Matrix(op * dt)) %*% Q), 0))
  if (startsWith(methode, "odeint::")) return(pmax(bdr_integrate_odeint(op$ptr, Q, 0, dt, atol, rtol, methode), 0))
  y <- deSolve::ode(y = Q, times = c(0, dt), func = op$rhs, parms = NULL, method = "lsoda", atol = atol, rtol = rtol)
  pmax(as.numeric(y[2, -1]), 0)
}

# ---- node transitions ---------------------------------------------------
# An event consumes lineages (for a speciation: the parent; for a reticulation: the hosts and the ghost parents)
# and produces lineages (the daughters; the continuing lineages of the hosts; the hybrid).  A consumed lineage is
# either tracked (its type is a bit of the mask) or pooled.
#   speciation   the parent can be of any type.  A tracked parent: its bit is summed over.  A pooled parent is
#                a 0-species with probability a0/p and a 1-species with probability a1/p (exchangeable pool).
#   reticulation each consumed lineage must be a 1-species.  A tracked lineage: its bit must be 1.  The q pooled
#                lineages that are consumed are all 1-species with probability
#                a1 (a1 - 1) ... (a1 - q + 1) / (p (p - 1) ... (p - q + 1)).
# Every produced lineage is a 0-species.  It becomes tracked (a new bit, 0) or pooled (a0 + 1).  A ghost parent
# leaves an unobserved 0-species behind (n0 + 1).  `track` says for every edge of the network whether the
# lineage is tracked.  Returns the new Q and the new tracked lineages and pool size.
bdr_event <- function(ev, Q, trk, p, track, pars, nmax) {
  m <- length(trk)
  tb <- bdr_state_table(m, p, nmax)
  a0 <- tb$a0; a1 <- p - a0
  N <- m + p + tb$n0 + tb$n1
  r <- bdr_rates_vec(pars, N)
  rate <- if (ev$type == "S") r$lambda else if (ev$type == "G") r$etai else r$etah
  slot <- match(ev$consumed$edge, trk)                 # NA: the consumed lineage is pooled
  istrk <- !is.na(slot)
  if (ev$type == "S") {
    if (istrk) {
      variants <- list(list(w = rate, da0 = 0L, dp = 0L))
    } else {                                           # a pooled parent
      variants <- list(list(w = rate * a0 / p, da0 = -1L, dp = -1L), list(w = rate * a1 / p, da0 = 0L, dp = -1L))
    }
  } else {
    w <- rate; q <- 0L
    for (j in seq_along(slot)) {
      if (istrk[j]) {
        w <- w * (tb$bits[[slot[j]]] == 1L)
      } else {
        w <- w * (a1 - q) / (p - q); q <- q + 1L
      }
    }
    variants <- list(list(w = w, da0 = 0L, dp = -q))
  }
  kept <- setdiff(seq_len(m), slot[istrk])
  prod_trk <- track[as.character(ev$produced)]
  m2 <- length(kept) + sum(prod_trk); npool <- sum(!prod_trk)
  ghost <- sum(ev$consumed$kind == "ghost")
  mask2 <- integer(length(tb$mask))
  for (j in seq_along(kept)) mask2 <- bitwOr(mask2, bitwShiftL(tb$bits[[kept[j]]], j - 1L))
  Q2 <- numeric(0)
  for (v in variants) {
    p2 <- p + v$dp + npool
    if (length(Q2) == 0) Q2 <- numeric(bdr_state_dim(m2, p2, nmax))
    val <- Q * v$w
    dst <- bdr_idx(mask2, a0 + v$da0 + npool, tb$n0 + ghost, tb$n1, m2, p2, nmax)
    ok <- which(val > 0 & is.finite(val) & !is.na(dst))
    if (length(ok)) {
      s <- rowsum(val[ok], dst[ok], reorder = FALSE)
      ix <- as.integer(rownames(s))
      Q2[ix] <- Q2[ix] + as.numeric(s)
    }
  }
  list(Q = Q2, trk = c(trk[kept], ev$produced[prod_trk]), p = p + variants[[1]]$dp + npool)
}

# ---- network preparation --------------------------------------------------
# Reads the structure of the network: the nodes that are events (speciations and reticulations), in order
# of decreasing age, with the lineages that every event consumes and produces, and the way in which every
# reticulation node is attached to its two parents.
bdr_net_prepare <- function(net) {
  nd <- net$nodes; ed <- net$edges; nn <- nrow(nd)
  indeg <- tabulate(ed$to, nbins = nn); outdeg <- tabulate(ed$from, nbins = nn)
  root <- net$root
  if (indeg[root] != 0 || !(outdeg[root] %in% 1:2)) stop("The root must have no parent and one (stem) or two (crown) children")
  tips <- which(outdeg == 0 & indeg == 1)               # (an introgression node has two parents and no child)
  if (any(nd$age[tips] > 1e-8 * max(nd$age))) {
    stop("The network contains tips that are not at the present (extinct species). Use the network of extant species, e.g. sim$tes.")
  }
  bad <- which(seq_len(nn) != root & !((indeg == 1 & outdeg == 2) | (indeg == 2 & outdeg == 1) |
                                       (indeg == 2 & outdeg == 0) | (indeg == 1 & outdeg == 0)))
  if (length(bad)) stop("Unsupported node degrees at node(s): ", paste(bad, collapse = ", "))
  ntip <- length(tips)
  len <- nd$age[ed$from] - nd$age[ed$to]               # branch lengths (in time)
  if (any(len < -1e-8 * max(nd$age))) stop("A branch has a negative length: the network is not time-scaled")
  zero <- len <= 1e-8 * max(nd$age)                    # a branch of length zero
  isret <- indeg == 2
  in_e  <- split(seq_len(nrow(ed)), factor(ed$to,   levels = seq_len(nn)))
  out_e <- split(seq_len(nrow(ed)), factor(ed$from, levels = seq_len(nn)))

  # a branch of length zero is allowed only from an attachment node to a reticulation node
  badzero <- which(zero & !isret[ed$to])
  if (length(badzero)) {
    stop("The branch from node ", ed$from[badzero[1]], " to node ", ed$to[badzero[1]], " has length zero but does not end in a ",
         "reticulation node. Only the branches from a lineage to a reticulation node can have length zero (an attachment).")
  }
  att <- which(zero)                                   # the attachment branches (end in a reticulation node)
  attnode <- ed$from[att]
  if (anyDuplicated(attnode)) {
    stop("Node ", attnode[anyDuplicated(attnode)], " has two branches of length zero to reticulation nodes. A lineage can take part ",
         "in one reticulation at a time.")
  }
  for (v in attnode) {
    if (!(indeg[v] == 1 && outdeg[v] == 2) || v == root) {
      stop("Node ", v, " is the parent of a branch of length zero to a reticulation node, so it must be a node of a lineage ",
           "(one parent, two children): the lineage continues after the reticulation.")
    }
  }
  # a lineage (branch of positive length) is tracked in the exact method if it has an event ahead: it does not end in a tip
  ebound <- !zero & !(indeg[ed$to] == 1 & outdeg[ed$to] == 0)

  # the events: speciation nodes (not attachment nodes) and reticulation nodes, in order of decreasing age
  ord <- order(-nd$age, seq_len(nn))
  ord <- ord[ord != root & !(indeg[ord] == 1 & outdeg[ord] == 0) & !(ord %in% attnode)]
  events <- lapply(ord, function(v) {
    if (indeg[v] == 1) {
      return(list(node = v, age = nd$age[v], type = "S",
                  consumed = data.frame(edge = in_e[[v]], kind = "parent", stringsAsFactors = FALSE),
                  produced = out_e[[v]]))
    }
    ie <- in_e[[v]]; isatt <- zero[ie]
    if (outdeg[v] == 0 && !all(isatt)) {               # introgression: both parents must be attachments
      stop("The introgression node ", v, " has a branch of positive length (", format(max(len[ie]), digits = 3),
           ") from a parent. In the reconstructed network an introgression joins two lineages that both continue, ",
           "at the age of the introgression, so both of its branches must have length zero. ",
           "(An introgression with a partner that has no extant descendants leaves no trace in the network.)")
    }
    cons_edge <- integer(0); cons_kind <- character(0); prod <- integer(0)
    for (e in ie) {
      if (zero[e]) {                                   # attachment: the host lineage ends here and continues as another branch
        u <- ed$from[e]; o <- out_e[[u]]
        cons_edge <- c(cons_edge, in_e[[u]]); cons_kind <- c(cons_kind, "host"); prod <- c(prod, o[!zero[o]])
      } else {                                         # ghost parent: the lineage ends at the reticulation node
        cons_edge <- c(cons_edge, e); cons_kind <- c(cons_kind, "ghost")
      }
    }
    if (outdeg[v] == 1) prod <- c(prod, out_e[[v]])    # the hybrid
    type <- if (outdeg[v] == 0) "G" else c("HGG", "HAG", "HAA")[sum(isatt) + 1]
    list(node = v, age = nd$age[v], type = type,
         consumed = data.frame(edge = cons_edge, kind = cons_kind, stringsAsFactors = FALSE), produced = prod)
  })
  # the largest number of tracked lineages in the exact method
  trk <- out_e[[root]][ebound[out_e[[root]]]]; mmax <- length(trk)
  for (ev in events) {
    trk <- c(setdiff(trk, ev$consumed$edge), ev$produced[ebound[ev$produced]])
    mmax <- max(mmax, length(trk))
  }
  list(events = events, kinit = outdeg[root], init = out_e[[root]], ebound = ebound, S = ntip, age = nd$age[root],
       nattach = length(att), max_tracked = mmax)
}

#' Log-likelihood of a network
#'
#' Internal workhorse of \code{\link{bdr_loglik}}.
#' @inheritParams bdr_loglik
#' @return The log-likelihood.
#' @keywords internal
bdr_loglik_net <- function(pars1, pars2, net, missnumspec = 0L, root_state = "all0", methode = bdr_methods[1],
                           lineage_types = "exact") {
  methode <- match.arg(methode, bdr_methods)
  lineage_types <- match.arg(lineage_types, c("exact", "pooled"))
  nmax    <- as.integer(round(pars2[1]))
  verbose <- length(pars2) >= 3 && isTRUE(as.logical(pars2[3]))
  cond <- if (length(pars2) >= 2 && !is.na(pars2[2])) as.integer(pars2[2]) else 0L
  if (!cond %in% 0:2) stop("cond = ", cond, " is not implemented; use 0, 1 or 2")
  nmaxc <- if (length(pars2) >= 6 && !is.na(pars2[6])) as.integer(round(pars2[6])) else nmax   # nmax of the conditioning
  atol <- if (length(pars2) >= 4 && !is.na(pars2[4])) pars2[4] else 1e-14   # tolerances of the ODE solver
  rtol <- if (length(pars2) >= 5 && !is.na(pars2[5])) pars2[5] else 1e-10
  maxtrk <- if (length(pars2) >= 7 && !is.na(pars2[7])) as.integer(round(pars2[7])) else 10L   # largest number of tracked lineages
  if (length(pars1) != 7 || anyNA(pars1) || any(pars1 < 0)) return(-Inf)
  prep <- bdr_net_prepare(net)
  if (lineage_types == "exact" && prep$max_tracked > maxtrk) {
    stop("The exact likelihood needs to track the types of ", prep$max_tracked, " lineages at the same time (more than max_tracked = ",
         maxtrk, "; pars2[7]): the cost grows as 2^", prep$max_tracked, ". Increase max_tracked, or use lineage_types = \"pooled\", ",
         "which treats the lineages as exchangeable (an approximation).")
  }
  track <- if (lineage_types == "exact") prep$ebound else rep(FALSE, length(prep$ebound))
  names(track) <- seq_along(track)
  genv <- new.env()
  gen <- function(m, p) {
    key <- paste(m, p)
    if (is.null(genv[[key]])) genv[[key]] <- if (methode == "analytical") bdr_generator(m, p, pars1, nmax) else
      bdr_rhs_setup(m, p, pars1, nmax, cpp = startsWith(methode, "odeint::"))
    genv[[key]]
  }

  # initial state: the lineages at the root, all 0-species ("all0"), or a uniform distribution of the number of
  # 1-species among them ("uniform"; the assignments with the same number are equally likely)
  trk <- prep$init[track[as.character(prep$init)]]
  p <- prep$kinit - length(trk); m <- length(trk); kf0 <- prep$kinit
  tb <- bdr_state_table(m, p, nmax)
  Q <- numeric(tb$d)
  if (root_state == "all0") {
    Q[bdr_idx(0L, p, 0L, 0L, m, p, nmax)] <- 1
  } else {
    sel <- which(tb$n0 == 0 & tb$n1 == 0)
    ones <- tb$ot[sel] + (p - tb$a0[sel])
    Q[sel] <- choose(p, p - tb$a0[sel]) / (choose(kf0, ones) * (kf0 + 1))
  }
  loglik <- 0; tprev <- prep$age

  for (ev in prep$events) {
    Q <- bdr_propagate(Q, gen(length(trk), p), tprev - ev$age, atol, rtol, methode)
    res <- bdr_event(ev, Q, trk, p, track, pars1, nmax)
    Q <- res$Q; trk <- res$trk; p <- res$p
    total <- sum(Q)
    if (!is.finite(total) || total <= 0) return(-Inf)
    loglik <- loglik + log(total)
    Q <- Q / total
    tprev <- ev$age
  }

  # present: all states with mm unobserved species, of any type.  The unobserved species that are still alive at
  # the present are the missing species.  Whether such a species has a subpopulation (n1) or not (n0) does not
  # matter for the observation, so every split mm = n0 + n1 counts, just as the types of the observed lineages
  # are summed over (all values of a0 and all masks).  (Versions up to 0.2.9 counted only n0 = mm, n1 = 0.)
  m <- length(trk)
  Q <- bdr_propagate(Q, gen(m, p), tprev, atol, rtol, methode)
  tb <- bdr_state_table(m, p, nmax)
  p_final <- sum(Q[tb$n0 + tb$n1 == as.integer(missnumspec)])
  if (!is.finite(p_final) || p_final <= 0) return(-Inf)
  S <- prep$S; mm <- as.integer(missnumspec)
  ll <- loglik + log(p_final) - lgamma(S + mm + 1) + lgamma(S + 1) + lgamma(mm + 1)
  if (cond %in% 1:2) {
    # conditioning (see bdr_cond.R): divide by the probability of the conditioning event
    lnorm <- bdr_cond_logprob(pars1, prep$age, prep$kinit, S, mm, nmaxc, cond, root_state, atol, rtol, methode = methode)
    if (!is.finite(lnorm)) return(-Inf)
    ll <- ll - lnorm
  }
  if (verbose) cat(sprintf("Parameters: %s  Loglikelihood: %f\n", paste(round(pars1, 5), collapse = " "), ll))
  as.numeric(ll)
}
