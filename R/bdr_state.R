# bdr_state.R
#
# The state space of the likelihood (version 1.0.0).  See the header of bdr_loglik_net.R for the meaning of the state.
#
#   tracked entities   a list of m entities; entity i has radix rad[i]:
#                        rad 2  a single lineage:  digit 0 = lone 0-species, 1 = 1-species whose other subpopulation is
#                               not observed (hidden partner)
#                        rad 5  a pair of lineages from one subdivision: digit d < 4: the two lineages are independent
#                               (b1 = d %% 2, b2 = d %/% 2, each bit says that the lineage has a hidden partner);
#                               digit 4: the pair is pending (the two lineages are the two subpopulations of ONE 1-species)
#   pooled lineages    L lineages that go straight to a tip.  Composition (a0, q): a0 lone 0-species, q pending pairs
#                      (2 q lineages), and hs = L - a0 - 2 q lineages that are 1-species with a hidden partner.
#   unobserved species n0 (0-species) and n1 (1-species) with n0 + n1 <= nmax.
# A state is packed into a flat vector: (n0, n1) pair fastest, then the code of the digits of the entities (mixed radix,
# entity 1 fastest), then the pooled composition.

.BDR_cache <- new.env()

# The pooled compositions (a0, q) of L pooled lineages: a0 >= 0, q >= 0, a0 + 2 q <= L.
BDR_pool_table <- function(L) {
  key <- paste0("pool", L)
  pt <- .BDR_cache[[key]]
  if (is.null(pt)) {
    a0 <- integer(0); q <- integer(0)
    for (qq in 0:(L %/% 2)) { a0 <- c(a0, 0:(L - 2 * qq)); q <- c(q, rep(qq, L - 2 * qq + 1)) }
    lk <- matrix(NA_integer_, L + 1, L %/% 2 + 1)
    lk[cbind(a0 + 1, q + 1)] <- seq_along(a0)
    pt <- list(a0 = a0, q = q, lk = lk, n = length(a0), L = L)
    assign(key, pt, envir = .BDR_cache)
  }
  pt
}

# index (1-based) of the composition (a0, q) in the pool of L lineages; NA if it does not exist (vectorized)
BDR_pool_idx <- function(L, a0, q) {
  pt <- BDR_pool_table(L)
  ok <- a0 >= 0 & q >= 0 & a0 + 2 * q <= L
  out <- rep(NA_integer_, length(ok))
  if (any(ok, na.rm = TRUE)) {
    ok[is.na(ok)] <- FALSE
    out[ok] <- pt$lk[cbind(a0[ok] + 1, q[ok] + 1)]
  }
  out
}

# the table of the states for entities with radices rad, L pooled lineages and at most nmax unobserved species
BDR_state_table <- function(rad, L, nmax) {
  key <- paste(paste(rad, collapse = ""), L, nmax)
  tb <- .BDR_cache[[key]]
  if (is.null(tb)) {
    m <- length(rad)
    NR <- if (m) prod(rad) else 1L
    pt <- BDR_pool_table(L); np <- BDR_npairs(nmax)
    pairs <- do.call(rbind, lapply(0:nmax, function(n0) cbind(n0, 0:(nmax - n0))))
    stride <- if (m) c(1, cumprod(rad))[seq_len(m)] else numeric(0)
    code <- rep(rep(0:(NR - 1), each = np), times = pt$n)
    dig <- lapply(seq_len(m), function(i) as.integer((code %/% stride[i]) %% rad[i]))
    reps <- NR * pt$n
    tb <- list(rad = rad, m = m, NR = NR, L = L, nmax = nmax, stride = stride, dig = dig, code = as.integer(code),
               a0 = rep(pt$a0, each = NR * np), q = rep(pt$q, each = NR * np),
               n0 = rep(pairs[, 1], times = reps), n1 = rep(pairs[, 2], times = reps),
               d = np * NR * pt$n)
    tb$hs <- L - tb$a0 - 2L * tb$q
    # counts of the observed species of every kind
    Z <- tb$a0; Hp <- tb$hs; Qt <- tb$q
    for (i in seq_len(m)) {
      d <- dig[[i]]
      if (rad[i] == 2) {
        Z <- Z + (d == 0L); Hp <- Hp + (d == 1L)
      } else {
        b1 <- d %% 2L; b2 <- d %/% 2L; pend <- d == 4L
        Z <- Z + ifelse(pend, 0L, (b1 == 0L) + (b2 == 0L)); Hp <- Hp + ifelse(pend, 0L, b1 + b2); Qt <- Qt + pend
      }
    }
    tb$Z <- Z; tb$Hp <- Hp; tb$Qt <- Qt
    tb$N <- Z + 2L * Hp + 2L * Qt + tb$n0 + 2L * tb$n1            # number of subpopulations
    tb$nsp0 <- Z + tb$n0                                           # all 0-species
    tb$nsp1 <- Hp + Qt + tb$n1                                     # all 1-species
    assign(key, tb, envir = .BDR_cache)
  }
  tb
}

# Index of a destination state.  `dig` is a list of m2 digit vectors (or scalars), a0, q, n0, n1 vectors (or
# scalars) of the destination.  Returns NA outside the state space.
BDR_dst <- function(rad2, L2, nmax, dig, a0, q, n0, n1, n) {
  m2 <- length(rad2)
  stride <- if (m2) c(1, cumprod(rad2))[seq_len(m2)] else numeric(0)
  NR <- if (m2) prod(rad2) else 1
  code <- rep(0, n)
  for (i in seq_len(m2)) code <- code + dig[[i]] * stride[i]
  pj <- BDR_pool_idx(L2, rep_len(a0, n), rep_len(q, n))
  pr <- BDR_pair_index(rep_len(n0, n), rep_len(n1, n), nmax)
  idx <- ((pj - 1) * NR + code) * BDR_npairs(nmax) + pr + 1
  as.integer(idx)
}

# the number of configurations of the tracked entities
BDR_nconf <- function(rad) if (length(rad)) prod(rad) else 1
