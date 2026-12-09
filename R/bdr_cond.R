# bdr_cond.R
#
# Conditioning of the likelihood, as in DDD::dd_loglik (pars2[2] = cond):
#   cond = 0  conditioning on the crown (or stem) age only
#   cond = 1  also conditioning on non-extinction of the phylogeny: for a crown, BOTH crown lineages
#             have extant descendants (for a stem: at least one extant species)
#   cond = 2  also conditioning on the total number of extant species, S + missnumspec
#             (and, for a crown, on both crown lineages having extant descendants)
# The conditioned likelihood is the likelihood divided by the probability of the conditioning event,
# computed here for the model with the unconditioned process of species numbers.
#
# WHY NOT THE SHORTCUT OF DDD.  In DDD the probability of non-extinction is a weighted sum of the Q
# equation without branching events; the weights rely on all species being exchangeable.  Here the
# species differ (with or without a second subpopulation) and a hybrid can descend from both crown lineages, so the
# probability is computed directly.
#
# THE PROCESS.  The species are counted in four classes
#   n1: 0-species without ancestry in crown lineage A     n2: 0-species with ancestry in A
#   n3: 1-species without ancestry in A                   n4: 1-species with ancestry in A
# (both subpopulations of a 1-species have the same ancestry).  A subdivision turns a 0-species into a 1-species of
# the same class; a loss of a subpopulation turns a 1-species into a 0-species of the same class; a completion of a
# speciation turns a 1-species into two 0-species of its class; an extinction removes a species (of either type).  A
# hybridization removes a 0-species parent and turns a 1-species parent into a 0-species of its class (the other
# subpopulation continues), and creates a new 0-species with the union of the two ancestries.  An introgression changes no
# species and no ancestry, so it does not occur in the process.  With dd_type = "population" only the subdivision depends on
# N, the number of subpopulations: N = n1 + n2 + 2 (n3 + n4); with dd_type = "species" the completion and the hybridization
# depend on N, the number of species: N = n1 + n2 + n3 + n4 (see bdr_utils.R).  Every species descends from crown lineage A, from crown lineage B, or from
# both.  A crown lineage has sampled descendants if and only if some extant species has it in its ancestry.  The probability
# that crown lineage A has no extant descendant is the mass of the states with n2 = n4 = 0, the probability that
# everything is extinct is the mass of the state with no species, and, by the symmetry of the two crown
# lineages,
#    P(both crown lineages survive) = 1 - 2 P(A extinct) + P(all extinct).
# The forward equation of this process is solved with the same device as the likelihood: a right-hand side
# made of shifted copies of the state vector (gather with precomputed indices; no matrix).

.BDR_cond_cache <- new.env()

# the position in the index array of the states of the active classes (columns of m)
BDR_cond_lin <- function(m, cap, act) {
  lin <- 1
  for (j in seq_along(act)) lin <- lin + m[, act[j]] * (cap + 1)^(j - 1)
  lin
}

# all states (n1, n2, n3, n4) with n_i >= 0 and sum <= cap in which only the ACTIVE classes can be
# populated, and an index array
BDR_cond_states <- function(cap, act = 1:4) {
  key <- paste(cap, paste(act, collapse = ""))
  st <- .BDR_cond_cache[[key]]
  if (!is.null(st)) return(st)
  if (length(act) == 4) {
    rows <- vector("list", (cap + 1) * (cap + 2) / 2); k <- 0
    for (n1 in 0:cap) for (n2 in 0:(cap - n1)) {
      r3 <- cap - n1 - n2
      n3 <- rep(0:r3, times = r3 + 1 - 0:r3)
      n4 <- unlist(lapply(0:r3, function(a) 0:(r3 - a)))
      k <- k + 1; rows[[k]] <- cbind(n1, n2, n3, n4)
    }
    tb <- do.call(rbind, rows)
  } else {                                           # two active classes
    g <- expand.grid(a = 0:cap, b = 0:cap); g <- g[g$a + g$b <= cap, ]
    tb <- matrix(0, nrow(g), 4); tb[, act[1]] <- g$a; tb[, act[2]] <- g$b
  }
  idx <- integer((cap + 1)^length(act)); idx[BDR_cond_lin(tb, cap, act)] <- seq_len(nrow(tb))
  st <- list(tb = tb, idx = idx, d = nrow(tb), act = act)
  assign(key, st, envir = .BDR_cond_cache)
  st
}

# the right-hand side of the forward equation (gather form, as in BDR_rhs_setup)
BDR_cond_rhs_setup <- function(cap, pars, act = 1:4, dd_type = "population") {
  st <- BDR_cond_states(cap, act); tb <- st$tb; d <- st$d
  inact <- setdiff(1:4, act)
  n1 <- tb[, 1]; n2 <- tb[, 2]; n3 <- tb[, 3]; n4 <- tb[, 4]
  N <- BDR_dd_count(dd_type, n1 + n2, n3 + n4)      # the number of subpopulations ("population") or of species ("species")
  r <- BDR_rates_vec(pars, N, dd_type)
  s0 <- n1 + n2; s1 <- n3 + n4
  ch2 <- function(x) x * (x - 1) / 2
  dg <- -(r$ls * s0 + (r$mus + r$lam) * s1 + r$mu * (s0 + s1) + r$eh00 * ch2(s0) + r$eh01 * s0 * s1 + r$eh11 * ch2(s1))
  coef <- list(r$ls * n1, r$ls * n2,                                      # subdivision
               r$mus * n3, r$mus * n4,                                    # loss of a subpopulation
               r$lam * n3, r$lam * n4,                                    # completion of a speciation
               r$mu * n1, r$mu * n2, r$mu * n3, r$mu * n4,                # extinction
               r$eh00 * ch2(n1), r$eh00 * n1 * n2, r$eh00 * ch2(n2),      # hybridization of two 0-species
               r$eh01 * n1 * n3, r$eh01 * n1 * n4, r$eh01 * n2 * n3, r$eh01 * n2 * n4,   # a 0-species and a 1-species
               r$eh11 * ch2(n3), r$eh11 * n3 * n4, r$eh11 * ch2(n4))      # two 1-species
  shift <- rbind(c(-1, 0, 1, 0), c(0, -1, 0, 1),
                 c(1, 0, -1, 0), c(0, 1, 0, -1),
                 c(2, 0, -1, 0), c(0, 2, 0, -1),
                 c(-1, 0, 0, 0), c(0, -1, 0, 0), c(0, 0, -1, 0), c(0, 0, 0, -1),
                 c(-1, 0, 0, 0), c(-1, 0, 0, 0), c(0, -1, 0, 0),
                 c(1, 0, -1, 0), c(-1, 2, 0, -1), c(1, 0, -1, 0), c(0, 1, 0, -1),
                 c(3, 0, -2, 0), c(1, 2, -1, -1), c(0, 3, 0, -2))
  nt <- nrow(shift); S <- matrix(d + 1L, d, nt); C <- matrix(0, d, nt)
  for (i in seq_len(nt)) {
    src <- tb - matrix(shift[i, ], d, 4, byrow = TRUE)         # the source state of every destination state
    ok <- src[, 1] >= 0 & src[, 2] >= 0 & src[, 3] >= 0 & src[, 4] >= 0 & rowSums(src) <= cap
    if (length(inact)) ok <- ok & rowSums(src[, inact, drop = FALSE]) == 0
    sidx <- st$idx[BDR_cond_lin(src[ok, , drop = FALSE], cap, act)]
    S[ok, i] <- sidx
    C[ok, i] <- coef[[i]][sidx]
  }
  S <- as.vector(S); C <- as.vector(C)
  list(d = d, tb = tb, dg = dg, S = S, C = C, rhs = function(t, x, parms) {
    xx <- c(x, 0)
    list(dg * x + rowSums(matrix(C * xx[S], nrow = d)))
  })
}

# Solve the forward equation up to the largest number of species `cap`.  All transitions conserve
# probability, so 1 - sum(p) is the mass that left the truncation (the truncation error).
BDR_cond_solve <- function(pars, age, soc, cap, root_state, atol, rtol, act = 1:4, methode = "lsoda", dd_type = "population") {
  op <- BDR_cond_rhs_setup(cap, pars, act, dd_type)
  tb <- op$tb; d <- op$d
  idx <- BDR_cond_states(cap, act)$idx
  y0 <- numeric(d)
  # initial states: lineage A (class with ancestry in A) and lineage B (without ancestry in A), 0- or 1-species
  if (soc == 2) {
    st <- list(c(1, 1, 0, 0), c(0, 1, 1, 0), c(1, 0, 0, 1), c(0, 0, 1, 1))     # (A,B) = (0,0), (0,1), (1,0), (1,1)
    w <- if (root_state == "all0") c(1, 0, 0, 0) else c(1/3, 1/6, 1/6, 1/3)
  } else {
    st <- list(c(0, 1, 0, 0), c(0, 0, 0, 1))                                   # one species: 0 or 1
    w <- if (root_state == "all0") c(1, 0) else c(1/2, 1/2)
  }
  for (j in seq_along(st)) if (w[j] > 0) {
    v <- st[[j]]
    if (!all(v[setdiff(1:4, act)] == 0)) next                    # not in the restricted state space
    y0[idx[BDR_cond_lin(matrix(v, 1), cap, act)]] <- y0[idx[BDR_cond_lin(matrix(v, 1), cap, act)]] + w[j]
  }
  if (methode == "uniformization") {                               # the same right-hand side in C++, by uniformization
    p <- BDR_integrate_unif(BDR_rhs_create(op$dg, op$S, op$C), y0, age, rtol)
  } else if (startsWith(methode, "odeint::")) {                    # the same right-hand side in C++ (bdr_odeint.cpp)
    p <- BDR_integrate_odeint(BDR_rhs_create(op$dg, op$S, op$C), y0, 0, age, atol, rtol, methode)
  } else if (startsWith(methode, "scipy::")) {                     # the same arrays in Python (bdr_python.R)
    p <- BDR_py_propagate(BDR_py_operator(op$dg, op$S, op$C), y0, age, atol, rtol, methode)
  } else {                                                          # (a non-stiff method: no Jacobian of dimension d is needed)
    y <- deSolve::ode(y = y0, times = c(0, age), func = op$rhs, parms = NULL, method = "adams", atol = atol, rtol = rtol)
    p <- as.numeric(y[2, -1])
  }
  p <- pmax(p, 0)
  list(p = p, tb = tb, lost = 1 - sum(p))
}

# log of the probability of the conditioning event
#   cond = 1: both crown lineages survive (stem: the clade survives)
#   cond = 2: ... and the number of extant species is M = S + missnumspec
# The truncation (largest number of species) starts small and grows until the mass that leaves the
# truncation is below `masstol`, up to nmax + S + missnumspec (or the carrying capacity).  `nmax` is the
# nmax of the conditioning (nmax_cond).  If that limit is reached with a larger lost mass, a warning of
# class "BDR_cond_truncation" is given.
BDR_cond_logprob <- function(pars, age, soc, S, missnumspec, nmax, cond, root_state = "all0",
                             atol = 1e-14, rtol = 1e-10, masstol = 1e-6, methode = "lsoda", dd_type = "population") {
  pars <- BDR_pars11(pars)
  M <- S + missnumspec
  K <- pars[7]
  capmax <- nmax + S + missnumspec
  if (is.finite(K)) capmax <- min(capmax, ceiling(K) + 1)      # with diversity-dependence N cannot exceed K
  capmax <- max(capmax, M, soc)
  cap <- min(capmax, max(M, soc, 10L))
  # restrict the state space to the classes that can be populated (exact)
  act <- 1:4
  if (soc == 1) {
    act <- c(2, 4)                                   # all species descend from the single root species
  } else if (pars[2] == 0 && root_state == "all0") {
    act <- c(1, 2)                                   # without subdivision there are no 1-species
  }
  repeat {
    sol <- BDR_cond_solve(pars, age, soc, cap, root_state, atol, rtol, act, methode, dd_type)
    if (sol$lost <= masstol || cap >= capmax) break
    cap <- min(capmax, ceiling(cap * 1.5))
  }
  if (sol$lost > masstol) {
    warning(structure(class = c("BDR_cond_truncation", "warning", "condition"),
      list(message = sprintf("conditioning: the truncation at %d species (nmax_cond = %d) loses %.2g of the probability mass, so the probability of the conditioning event is only approximate (error up to about %.2g); increase nmax_cond",
                             cap, as.integer(nmax), sol$lost, 2 * sol$lost),
           call = NULL, lost = sol$lost)))
  }
  p <- sol$p; tb <- sol$tb
  Ntot <- rowSums(tb)
  allext <- Ntot == 0
  Aext <- tb[, 2] == 0 & tb[, 4] == 0
  if (soc == 2) {
    prob <- if (cond == 1) 1 - 2 * sum(p[Aext]) + sum(p[allext]) else sum(p[Ntot == M]) - 2 * sum(p[Aext & Ntot == M])
  } else {
    prob <- if (cond == 1) 1 - sum(p[allext]) else sum(p[Ntot == M])
  }
  if (!is.finite(prob) || prob <= 0) return(-Inf)
  log(prob)
}
