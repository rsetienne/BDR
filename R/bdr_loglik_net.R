# bdr_loglik_net.R
#
# Likelihood of a phylogenetic NETWORK (class bdrnet, e.g. sim$tes) under the
# extended birth-death-reticulation model, summing over all interpretations
# of the nodes of the network.
#
# WHAT IS OBSERVED
#   The network of extant species: root, branching nodes (1 parent, 2 children),
#   reticulation nodes (2 parents, 1 child) and extant tips.  The type of a
#   node (speciation / subdivision; hybridization / introgression) is NOT
#   observed and is summed over.
#
# STATE
#   Observed lineages are of three kinds
#     free lineages    kf of them; a0 of them are 0-species, a1 = kf - a0 are
#                      1-species.  Their types are unknown; the types of the
#                      free lineages are treated as exchangeable, so that the
#                      probability that a specific free lineage is a 1-species
#                      is a1/kf (this is how 'we do not know whether an
#                      observed lineage is a 0- or a 1-species' is handled).
#     forced lineages  m of them: 1-species whose subpopulation branch is
#                      visible in the network and not yet used.  They are
#                      known to be 1-species and must keep their subpopulation
#                      (no subpopulation extinction, no speciation, no
#                      hybridization of that subpopulation) until the branch
#                      ends at a reticulation node.
#   plus the unobserved species n0, n1 as in main.tex.
#   Between nodes the dynamics are the master equation of main.tex in which
#   the observed-lineage events involve the FREE lineages only (the forced
#   lineages enter only through N and through the outflow terms).
#
# HIDDEN HYBRIDIZATIONS: the coefficients of the two hidden-hybridization terms
# in which an observed lineage takes part (free 1-lineage x unobserved 1-species,
# and two free 1-lineages) are 1, not the factors 2 and 3 of main.tex.  The
# factor 2 of the speciation terms arises because the observed lineage can
# continue via the parent or via the daughter, which gives the same observed
# network.  For a hybridization the lineage continuing via the hybrid would
# give a VISIBLE reticulation, so there is no such second history.  This was
# verified against simulations (see inst/validation/).
#
# INTERPRETATIONS (all with rate factors for ONE SPECIFIC lineage / pair, as
# in DDD where a node contributes lambda(N), not k * lambda(N)); N is the
# number of species just before the node
#   branching node, parent lineage free:
#     speciation                  lambda(N)   parent 0: both daughters 0-species
#                                             parent 1: parent becomes 0, its
#                                             subpopulation becomes the daughter
#     subdivision visible         lambda_s(N) parent must be a 0-species and
#                                             becomes a forced 1-species; the
#                                             subpopulation branch is the child
#                                             that enters a reticulation node
#   reticulation node with a child (hybridization), in-branches f1, f2, out-branch g:
#     both f1 and f2 are pending subpopulation branches
#                                 eta_h(N)    hosts become free 0-species, the
#                                             hybrid g is a new free 0-species
#     f1 pending, f2 a free lineage that is a 1-species whose own continuation
#       is unobserved after the node (it becomes an unobserved 0-species)
#                                 eta_h(N)
#     f1 and f2 both free 1-species lineages, both unobserved afterwards
#                                 eta_h(N)
#   reticulation node without a child (introgression), in-branches f1, f2:
#     both f1 and f2 must be pending subpopulation branches (an introgression
#     with a partner that has no extant descendants is not visible)
#                                 eta_i(N)    both hosts become free 0-species;
#                                             no species is created
#   An introgression has no direction: the two subpopulations exchange genes
#   in both directions.

.bdr_cache <- new.env()
# Statistics of the last likelihood evaluation: the largest number of interpretations of the nodes carried at
# one node (the cost of the likelihood grows with it).  Internal; for tests and diagnostics.
.bdr_stats <- new.env()

bdr_state_table <- function(kf, nmax) {
  key <- paste(kf, nmax)
  tb <- .bdr_cache[[key]]
  if (is.null(tb)) {
    pairs <- do.call(rbind, lapply(0:nmax, function(n0) cbind(n0, 0:(nmax - n0))))
    np <- nrow(pairs)
    tb <- data.frame(n0 = rep(pairs[, 1], kf + 1), n1 = rep(pairs[, 2], kf + 1),
                     a0 = rep(0:kf, each = np))
    assign(key, tb, envir = .bdr_cache)
  }
  tb
}

# vectorised version of bdr_idx (consistent with it); NA if out of range
bdr_idx_vec <- function(n0, n1, a0, kf, nmax) {
  np <- (nmax + 1) * (nmax + 2) / 2
  ok <- n0 >= 0 & n1 >= 0 & n0 + n1 <= nmax & a0 >= 0 & a0 <= kf
  idx <- a0 * np + n0 * (nmax + 1) - n0 * (n0 - 1) / 2 + n1 + 1
  idx[!ok] <- NA
  as.integer(idx)
}

bdr_rates_vec <- function(pars, N) {
  f <- pmax(0, 1 - N / pars[7])
  list(lambda = pars[1] * f, lambdas = pars[2] * f,
       mu = rep(pars[3], length(N)), mus = rep(pars[4], length(N)),
       etah = pars[5] * f, etai = rep(pars[6], length(N)))
}

# The terms of the master equation for kf free lineages and m forced lineages.
# Returns the diagonal (loss) terms and, for each of the 14 gain terms, the coefficient
# of the SOURCE state and the shift (dn0, dn1, da0) from the source to the destination.
# Both the matrix form (bdr_generator) and the shift form (bdr_rhs_setup) use this list.
bdr_terms <- function(kf, m, pars, nmax) {
  tb <- bdr_state_table(kf, nmax)
  n0 <- tb$n0; n1 <- tb$n1; a0 <- tb$a0; a1 <- kf - a0
  N <- kf + m + n0 + n1
  r <- bdr_rates_vec(pars, N)
  n1t <- n1 + a1 + m                          # all 1-species, free and forced
  diag <- -(r$lambda * N + r$lambdas * (n0 + a0) + r$mu * N +
            r$mus * n1t + r$etah * n1t * (n1t - 1) / 2 +
            r$etai * n1t * (n1t - 1) / 2)
  coef <- list(
    (n0 + 2 * a0) * r$lambda,        # speciation in n0 or free 0-lineage
    n1 * r$lambda,                   # speciation in n1
    2 * a1 * r$lambda,               # speciation in free 1-lineage
    n0 * r$lambdas,                  # subdivision of n0
    a0 * r$lambdas,                  # subdivision of free 0-lineage
    n0 * r$mu,                       # extinction of n0
    n1 * r$mu,                       # extinction of n1
    n1 * r$mus,                      # subpopulation extinction in n1
    a1 * r$mus,                      # subpopulation extinction, free 1-lineage
    n1 * (n1 - 1) / 2 * r$etah,      # hybridization of two n1
    a1 * n1 * r$etah,                # hybridization free 1-lineage x unobserved n1 (hidden hybrid)
    n1 * (n1 - 1) / 2 * r$etai,      # introgression of two unobserved 1-species
    a1 * n1 * r$etai,                # introgression of a free 1-lineage and an unobserved 1-species
    a1 * (a1 - 1) / 2 * r$etah)      # hybridization of two free 1-lineages (hidden hybrid)
  shift <- rbind(c(1, 0, 0), c(2, -1, 0), c(1, 0, 1), c(-1, 1, 0), c(0, 0, -1), c(-1, 0, 0), c(0, -1, 0),
                 c(1, -1, 0), c(0, 0, 1), c(3, -2, 0), c(2, -1, 1), c(2, -2, 0), c(1, -1, 1), c(1, 0, 2))
  list(tb = tb, diag = diag, coef = coef, shift = shift)
}

# Generator matrix (dQ/dt = A Q); used with a matrix exponential (methode = "analytical")
bdr_generator <- function(kf, m, pars, nmax) {
  tt <- bdr_terms(kf, m, pars, nmax); tb <- tt$tb; d <- nrow(tb)
  A <- matrix(0, d, d)
  A[cbind(1:d, 1:d)] <- tt$diag
  for (i in seq_along(tt$coef)) {
    sh <- tt$shift[i, ]; coef <- tt$coef[[i]]
    dst <- bdr_idx_vec(tb$n0 + sh[1], tb$n1 + sh[2], tb$a0 + sh[3], kf, nmax)
    ok <- !is.na(dst) & coef > 0
    if (any(ok)) { ij <- cbind(dst[ok], which(ok)); A[ij] <- A[ij] + coef[ok] }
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
bdr_rhs_setup <- function(kf, m, pars, nmax, cpp = FALSE) {
  tt <- bdr_terms(kf, m, pars, nmax); tb <- tt$tb; d <- nrow(tb)
  nt <- nrow(tt$shift)
  S <- matrix(d + 1L, d, nt); C <- matrix(0, d, nt)
  for (i in seq_len(nt)) {
    sh <- tt$shift[i, ]
    src <- bdr_idx_vec(tb$n0 - sh[1], tb$n1 - sh[2], tb$a0 - sh[3], kf, nmax)   # NA outside the state space
    ok <- !is.na(src)
    S[ok, i] <- src[ok]
    C[ok, i] <- tt$coef[[i]][src[ok]]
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

# add w * Q (shifted) to Q2
bdr_shift <- function(Q, tb, w, dn0, dn1, da0, kf2, nmax, Q2) {
  src <- which(Q > 0 & w != 0 & is.finite(w))
  if (!length(src)) return(Q2)
  dst <- bdr_idx_vec(tb$n0[src] + dn0, tb$n1[src] + dn1, tb$a0[src] + da0, kf2, nmax)
  ok <- !is.na(dst)
  Q2[dst[ok]] <- Q2[dst[ok]] + (Q[src] * w[src])[ok]
  Q2
}

# ---- node transitions ---------------------------------------------------
# Each returns the new Q vector (dimension for kf2 free lineages)
bdr_tr <- function(type, Q, kf, m, pars, nmax) {
  tb <- bdr_state_table(kf, nmax)
  a0 <- tb$a0; a1 <- kf - a0
  N <- kf + m + tb$n0 + tb$n1
  r <- bdr_rates_vec(pars, N)
  kf2 <- switch(type, S = kf + 1, D = kf - 1, H1 = kf + 3, H2 = kf + 1, H3 = kf - 1, G = kf + 2)
  Q2 <- numeric(bdr_state_dim(kf2, nmax))
  sh <- function(w, dn0, dn1, da0) Q2 <<- bdr_shift(Q, tb, w, dn0, dn1, da0, kf2, nmax, Q2)
  if (type == "S") {
    sh(r$lambda * a0 / kf, 0, 0, 1)      # parent 0-species: parent stays 0, daughter 0
    sh(r$lambda * a1 / kf, 0, 0, 2)      # parent 1-species: parent -> 0, subpopulation -> daughter
  } else if (type == "D") {
    sh(r$lambdas * a0 / kf, 0, 0, -1)    # free 0-lineage becomes a forced 1-lineage
  } else if (type == "H1") {
    sh(r$etah, 0, 0, 3)                  # both hosts freed, hybrid new
  } else if (type == "H2") {
    sh(r$etah * a1 / kf, 1, 0, 2)        # one host freed, hybrid new, ghost parent -> unobserved 0-species
  } else if (type == "H3") {
    if (kf >= 2) sh(r$etah * a1 * (a1 - 1) / (kf * (kf - 1)), 2, 0, 1)
  } else if (type == "G") {
    sh(r$etai, 0, 0, 2)                  # both hosts freed, no species created
  }
  Q2
}

# ---- network preparation --------------------------------------------------
bdr_net_prepare <- function(net, prune = TRUE) {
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
  in_e  <- split(seq_len(nrow(ed)), factor(ed$to,   levels = seq_len(nn)))
  out_e <- split(seq_len(nrow(ed)), factor(ed$from, levels = seq_len(nn)))
  ord <- order(-nd$age, seq_len(nn)); ord <- ord[ord != root & !(indeg[ord] == 1 & outdeg[ord] == 0)]
  impossible <- FALSE
  events <- lapply(ord, function(v) {
    ev <- list(node = v, age = nd$age[v],
               kind = if (indeg[v] == 1) "branching" else if (outdeg[v] == 1) "reticulation" else "introgression",
               in_e = in_e[[v]], out_e = out_e[[v]])
    if (ev$kind == "branching") {
      # Interpretations of a branching node: speciation (allow_S) or subdivision with one child branch as the
      # subpopulation branch, which must end in a reticulation node (sub_ok).  The lookahead (prune = TRUE)
      # removes interpretations that would die later; it is exact:
      #  (1) a child branch that enters an introgression node (two parents, no child) must be the
      #      subpopulation branch, because both parents of an introgression must be visible subdivisions:
      #      no speciation, and only that child can be the subpopulation branch (two such children: impossible);
      #  (2) the host lineage (the other child) cannot reach another node before the subpopulation branch has
      #      been used: a forced lineage cannot branch and a pending subpopulation cannot be a ghost parent.
      #      So the subdivision is impossible if the next node of the host is older than the node where
      #      the subpopulation branch ends, or is that node itself.
      ch <- ev$out_e; tg <- ed$to[ch]
      enters <- indeg[tg] == 2
      allow_S <- TRUE; sub_ok <- ch[enters]
      if (prune) {
        must <- enters & outdeg[tg] == 0
        if (any(must)) { allow_S <- FALSE; sub_ok <- if (sum(must) == 1) ch[must] else integer(0) }
        if (length(sub_ok)) {
          ok <- vapply(sub_ok, function(e) { o <- ch[ch != e]; r <- ed$to[e]; vp <- ed$to[o]
                                             !(nd$age[vp] > nd$age[r]) && vp != r }, NA)
          sub_ok <- sub_ok[ok]
        }
        if (!allow_S && !length(sub_ok)) impossible <<- TRUE
      }
      ev$allow_S <- allow_S; ev$sub_ok <- sub_ok
    }
    ev
  })
  # an introgression needs two parents that are branching nodes (not the root, not a reticulation node)
  if (prune) for (v in which(indeg == 2 & outdeg == 0)) {
    par <- ed$from[ed$to == v]
    if (!all(indeg[par] == 1 & outdeg[par] == 2)) impossible <- TRUE
  }
  list(events = events, indeg = indeg, to = ed$to, kinit = outdeg[root],
       S = length(tips), age = nd$age[root], impossible = impossible)
}

bdr_merge_hyps <- function(lst) {
  if (!length(lst)) return(lst)
  keys <- vapply(lst, function(h) { o <- order(h$P); paste(h$P[o], h$host[o], collapse = ",") }, "")
  out <- list()
  for (k in unique(keys)) {
    sel <- which(keys == k); h <- lst[[sel[1]]]
    if (length(sel) > 1) for (j in sel[-1]) h$Q <- h$Q + lst[[j]]$Q
    out[[length(out) + 1]] <- h
  }
  out
}

#' Log-likelihood of a network summed over node interpretations
#'
#' Internal workhorse of \code{\link{bdr_loglik}}.
#' @inheritParams bdr_loglik
#' @return The log-likelihood.
#' @keywords internal
bdr_loglik_net <- function(pars1, pars2, net, missnumspec = 0L, root_state = "all0", methode = bdr_methods[1], prune = TRUE) {
  methode <- match.arg(methode, bdr_methods)
  nmax    <- as.integer(round(pars2[1]))
  verbose <- length(pars2) >= 3 && isTRUE(as.logical(pars2[3]))
  cond <- if (length(pars2) >= 2 && !is.na(pars2[2])) as.integer(pars2[2]) else 0L
  if (!cond %in% 0:2) stop("cond = ", cond, " is not implemented; use 0, 1 or 2")
  nmaxc <- if (length(pars2) >= 6 && !is.na(pars2[6])) as.integer(round(pars2[6])) else nmax   # nmax of the conditioning
  atol <- if (length(pars2) >= 4 && !is.na(pars2[4])) pars2[4] else 1e-14   # tolerances of the ODE solver
  rtol <- if (length(pars2) >= 5 && !is.na(pars2[5])) pars2[5] else 1e-10
  if (length(pars1) != 7 || anyNA(pars1) || any(pars1 < 0)) return(-Inf)
  maxh <- 1L; on.exit(.bdr_stats$max_interpretations <- maxh)
  prep <- bdr_net_prepare(net, prune)
  if (isTRUE(prep$impossible)) return(-Inf)       # (lookahead) no interpretation of the nodes exists
  genv <- new.env()
  gen <- function(kf, m) {
    key <- paste(kf, m)
    if (is.null(genv[[key]])) genv[[key]] <- if (methode == "analytical") bdr_generator(kf, m, pars1, nmax) else
      bdr_rhs_setup(kf, m, pars1, nmax, cpp = startsWith(methode, "odeint::"))
    genv[[key]]
  }
  kf0 <- prep$kinit
  Q <- numeric(bdr_state_dim(kf0, nmax))
  if (root_state == "all0") {
    Q[bdr_idx(0L, 0L, kf0, kf0, nmax)] <- 1
  } else {
    for (a in 0:kf0) Q[bdr_idx(0L, 0L, a, kf0, nmax)] <- 1 / (kf0 + 1)
  }
  hyps <- list(list(P = integer(0), host = integer(0), kf = kf0, Q = Q))
  loglik <- 0; tprev <- prep$age

  for (ev in prep$events) {
    dt <- tprev - ev$age
    hyps <- lapply(hyps, function(h) { h$Q <- bdr_propagate(h$Q, gen(h$kf, length(h$P)), dt, atol, rtol, methode); h })
    new <- list()
    push <- function(P, host, kf, Qn) new[[length(new) + 1]] <<- list(P = P, host = host, kf = kf, Q = Qn)

    for (h in hyps) {
      m <- length(h$P); kf <- h$kf
      if (ev$kind == "branching") {
        e_in <- ev$in_e; ch <- ev$out_e
        if (e_in %in% h$host || kf < 1) next             # a forced lineage cannot branch
        if (ev$allow_S) push(h$P, h$host, kf + 1, bdr_tr("S", h$Q, kf, m, pars1, nmax))
        for (e in ev$sub_ok) {
          other <- ch[ch != e]
          push(c(h$P, e), c(h$host, other), kf - 1, bdr_tr("D", h$Q, kf, m, pars1, nmax))
        }
      } else if (ev$kind == "introgression") {
        f <- ev$in_e                                         # introgression: both parents must be visible
        if (all(f %in% h$P)) {
          keep <- !(h$P %in% f)
          push(h$P[keep], h$host[keep], kf + 2, bdr_tr("G", h$Q, kf, m, pars1, nmax))
        }
      } else {
        f <- ev$in_e; g <- ev$out_e
        pend <- f %in% h$P
        drop_sub <- function(fp) { k <- h$P != fp; list(P = h$P[k], host = h$host[k]) }
        if (all(pend)) {                                                    # hybridization, two visible donors
          P2 <- h$P[!(h$P %in% f)]; host2 <- h$host[!(h$P %in% f)]
          push(P2, host2, kf + 3, bdr_tr("H1", h$Q, kf, m, pars1, nmax))
        } else if (any(pend)) {
          fp <- f[pend]; fo <- f[!pend]; d <- drop_sub(fp)
          # hybridization with a ghost parent: fo must be a free lineage
          if (!(fo %in% h$host) && kf >= 1)
            push(d$P, d$host, kf + 1, bdr_tr("H2", h$Q, kf, m, pars1, nmax))
        } else {                                                            # hybridization, two ghost parents
          if (!any(f %in% h$host) && kf >= 2)
            push(h$P, h$host, kf - 1, bdr_tr("H3", h$Q, kf, m, pars1, nmax))
        }
      }
    }
    hyps <- bdr_merge_hyps(new)
    maxh <- max(maxh, length(hyps))
    total <- sum(vapply(hyps, function(h) sum(h$Q), 0))
    if (!is.finite(total) || total <= 0) return(-Inf)
    loglik <- loglik + log(total)
    hyps <- lapply(hyps, function(h) { h$Q <- h$Q / total; h })
    tprev <- ev$age
  }

  # present
  hyps <- lapply(hyps, function(h) { h$Q <- bdr_propagate(h$Q, gen(h$kf, length(h$P)), tprev, atol, rtol, methode); h })
  p_final <- 0
  for (h in hyps) if (length(h$P) == 0) {
    for (a in 0:h$kf) {
      idx <- bdr_idx(as.integer(missnumspec), 0L, a, h$kf, nmax)
      if (!is.na(idx)) p_final <- p_final + h$Q[idx]
    }
  }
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
