# bdr_terms.R
#
# The terms of the master equation between two nodes (version 1.0.0): dQ/dt = A Q, where Q is the vector of the
# states of bdr_state.R.  Q is the density of the history of the observed network so far, summed over the histories of the
# unobserved parts, and counted for the lineages of the observed network as LABELED: when an observed lineage subdivides without
# a second observed lineage, either of the two new subpopulations can be the one that is observed (factor 2, as the factor 2 of the
# hidden speciation of DDD).  Every event in which a subpopulation takes part has the probability 1/2 that it is the
# observed subpopulation (the other one is the hidden partner).
#
# THE EVENTS BETWEEN TWO NODES (the state does not change, or changes in a way that keeps the observed network):
#  unobserved species U0, U1 (counts n0, n1):  subdivision, loss, completion, extinction, hybridization of any two of them
#  an observed lone lineage:                   hidden subdivision (rate 2 lambda_s: factor 2, see above)
#  an observed lineage with a hidden partner:  loss of the partner (mu_s / 2), completion (lambda: the partner becomes an
#       unobserved 0-species), hidden hybridization of the PARTNER with an unobserved 0-species (eta_h01 / 2), with an
#       unobserved 1-species (eta_h11 / 2), or with the partner of another observed lineage (eta_h11 / 4); in all of
#       these the lineage becomes a lone 0-species
#  an observed pending pair:                   completion (lambda): two lone lineages
# Not terms (they are in the diagonal only, so they kill the history): every extinction of an observed species, every loss
# of a subpopulation that is observed, every hybridization in which an observed lineage takes part (the lineage would end
# in a hybrid node, which must be a node of the network) and every introgression between two observed lineages (it would
# be a node).  Introgressions in which a hidden subpopulation takes part change nothing and are left out.

# the lineage slots of the tracked entities: for slot k the entity ent[k] and the member mem[k] (0: a single lineage)
BDR_slots <- function(rad) {
  ent <- integer(0); mem <- integer(0)
  for (i in seq_along(rad)) {
    if (rad[i] == 2) { ent <- c(ent, i); mem <- c(mem, 0L) } else { ent <- c(ent, i, i); mem <- c(mem, 1L, 2L) }
  }
  list(ent = ent, mem = mem)
}

# the bit of slot k in every state: 1 if the lineage is a 1-species with a hidden partner, 0 if it is lone, NA if the lineage
# is a member of a pending pair
BDR_slot_bit <- function(tb, sl, k) {
  d <- tb$dig[[sl$ent[k]]]
  if (sl$mem[k] == 0L) return(d)
  ifelse(d == 4L, NA_integer_, if (sl$mem[k] == 1L) d %% 2L else d %/% 2L)
}

# the digit of the entity of slot k after the bit of the slot is set to `to` (valid where the bit is not NA)
BDR_slot_set <- function(tb, sl, k, to) {
  d <- tb$dig[[sl$ent[k]]]
  if (sl$mem[k] == 0L) return(rep(as.integer(to), length(d)))
  w <- if (sl$mem[k] == 1L) 1L else 2L
  b <- if (sl$mem[k] == 1L) d %% 2L else d %/% 2L
  as.integer(d + (to - b) * w)
}

BDR_terms <- function(rad, L, pars, nmax, dd_type = "population") {
  tb <- BDR_state_table(rad, L, nmax); d <- tb$d
  n0 <- tb$n0; n1 <- tb$n1; a0 <- tb$a0; q <- tb$q; hs <- tb$hs
  Z <- tb$Z; Hp <- tb$Hp; Qt <- tb$Qt; s0 <- tb$nsp0; s1 <- tb$nsp1
  r <- BDR_rates_vec(pars, if (dd_type == "species") s0 + s1 else tb$N, dd_type)   # N: species or subpopulations
  ch2 <- function(x) x * (x - 1) / 2
  visint <- r$ei00 * ch2(Z) + r$ei01 * Z * (Hp / 2 + Qt) + r$ei11 * (ch2(Hp) / 4 + Hp * Qt / 2 + ch2(Qt))
  diag <- -(r$ls * s0 + (r$mus + r$lam) * s1 + r$mu * (s0 + s1) +
              r$eh00 * ch2(s0) + r$eh01 * s0 * s1 + r$eh11 * ch2(s1) + visint)
  terms <- list()
  # a term: source coefficient, optional condition on the source, new digits of some entities (a named list: entity -> digits),
  # and the changes of the pooled composition and of the unobserved species
  add <- function(coef, cond = NULL, newdig = NULL, da0 = 0, dq = 0, dn0 = 0, dn1 = 0) {
    dg <- tb$dig
    if (length(newdig)) for (nm in names(newdig)) dg[[as.integer(nm)]] <- newdig[[nm]]
    dst <- BDR_dst(tb$rad, L, nmax, dg, a0 + da0, q + dq, n0 + dn0, n1 + dn1, d)
    if (!is.null(cond)) dst[is.na(cond) | !cond] <- NA
    terms[[length(terms) + 1]] <<- list(coef = rep_len(coef, d), dst = dst)
  }
  # ---- unobserved species
  add(n0 * r$ls, dn0 = -1, dn1 = 1)                      # subdivision
  add(n1 * r$mus, dn0 = 1, dn1 = -1)                     # loss of a subpopulation
  add(n1 * r$lam, dn0 = 2, dn1 = -1)                     # completion of a speciation
  add(n0 * r$mu, dn0 = -1)                               # extinction
  add(n1 * r$mu, dn1 = -1)
  add(r$eh00 * ch2(n0), dn0 = -1)                        # hybridization of two 0-species: one 0-species (the hybrid) remains
  add(r$eh01 * n0 * n1, dn0 = 1, dn1 = -1)               # 0 x 1: the 1-species continues as a 0-species, the hybrid is new
  add(r$eh11 * ch2(n1), dn0 = 3, dn1 = -2)               # 1 x 1: both continue as 0-species, the hybrid is new
  # ---- pooled lineages (aggregates)
  if (L > 0) {
    add(2 * r$ls * a0, da0 = -1)                         # hidden subdivision of a lone lineage
    add(r$mus / 2 * hs, da0 = 1)                         # loss of the hidden partner
    add(r$lam * hs, da0 = 1, dn0 = 1)                    # completion: the hidden partner becomes an unobserved 0-species
    add(r$eh01 / 2 * n0 * hs, da0 = 1)                   # the hidden partner hybridizes with an unobserved 0-species (n0 stays)
    add(r$eh11 / 2 * n1 * hs, da0 = 1, dn0 = 2, dn1 = -1)  # ... with an unobserved 1-species
    add(r$eh11 / 4 * ch2(hs), da0 = 2, dn0 = 1)          # ... with the hidden partner of another pooled lineage
    add(r$lam * q, dq = -1, da0 = 2)                     # completion of a pending pooled pair
  }
  # ---- tracked lineages
  sl <- BDR_slots(rad); K <- length(sl$ent)
  bits <- lapply(seq_len(K), function(k) BDR_slot_bit(tb, sl, k))
  for (k in seq_len(K)) {
    b <- bits[[k]]; e <- as.character(sl$ent[k])
    to0 <- BDR_slot_set(tb, sl, k, 0L); to1 <- BDR_slot_set(tb, sl, k, 1L)
    add(2 * r$ls, cond = b == 0L, newdig = setNames(list(to1), e))                              # hidden subdivision
    add(r$mus / 2, cond = b == 1L, newdig = setNames(list(to0), e))                            # loss of the hidden partner
    add(r$lam, cond = b == 1L, newdig = setNames(list(to0), e), dn0 = 1)                       # completion
    add(r$eh01 / 2 * n0, cond = b == 1L, newdig = setNames(list(to0), e))                      # partner x unobserved 0-species
    add(r$eh11 / 2 * n1, cond = b == 1L, newdig = setNames(list(to0), e), dn0 = 2, dn1 = -1)   # partner x unobserved 1-species
    if (L > 0) add(r$eh11 / 4 * hs, cond = b == 1L, newdig = setNames(list(to0), e), da0 = 1, dn0 = 1)   # partner x pooled partner
  }
  if (K >= 2) for (k in 1:(K - 1)) for (l in (k + 1):K) {                                      # partners of two tracked lineages
    cond <- bits[[k]] == 1L & bits[[l]] == 1L
    if (sl$ent[k] == sl$ent[l]) {                                                              # the two members of one pair
      nd <- list(as.integer(tb$dig[[sl$ent[k]]] - 3L)); names(nd) <- as.character(sl$ent[k])  # (b1, b2) = (1, 1) -> (0, 0)
    } else {
      nd <- list(BDR_slot_set(tb, sl, k, 0L), BDR_slot_set(tb, sl, l, 0L))
      names(nd) <- c(as.character(sl$ent[k]), as.character(sl$ent[l]))
    }
    add(r$eh11 / 4, cond = cond, newdig = nd, dn0 = 1)
  }
  # completion of a pending pair (digit 4 -> 0: two lone lineages)
  for (i in seq_along(rad)) if (rad[i] == 5) {
    add(r$lam, cond = tb$dig[[i]] == 4L, newdig = setNames(list(rep(0L, d)), as.character(i)))
  }
  list(tb = tb, diag = diag, terms = terms)
}
