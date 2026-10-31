# bdr_events.R
#
# The node transitions of the likelihood (version 1.0.0).  A node of the observed network is an event that must happen
# at that age.  The weights are the rates of the event for the SPECIFIC lineages that take part (as in DDD, where a node
# contributes lambda(N), not k lambda(N)), times the probability that the subpopulation that takes part is the observed
# lineage (1/2 for a 1-species: the other subpopulation is its partner).
#
#   subdivision  (D)  lineage c -> a pending pair (c1, c2).  c must be a lone 0-species.  Weight lambda_s(N), N before
#                     the event.
#   hybridization (H) lineages p1, p2 end in the hybrid node; the hybrid c is a new lone lineage.  Weight
#                     eta_h_ab (1/2)^(number of 1-species among the two parents).  A parent that is a 1-species with a
#                     hidden partner leaves the partner behind as an unobserved 0-species (n0 + 1); a parent that is a member
#                     of a pair leaves the other lineage of the pair behind as a lone lineage (if the pair was pending) or with its own
#                     type (if the two lineages were independent).  Two members of one pending pair cannot take part
#                     in one event (they are one species).
#   introgression (I) hosts h1, h2 go on as g1, g2 (nothing changes in the types).  Weight eta_i_ab (1/2)^(number of 1-species).

# the type bit of the lineage at position j of entity i (1 if the lineage is a 1-species: it has a hidden partner or is a
# member of a pending pair), whether it is a member of a pending pair, and the digit of the other lineage of the pair
bdr_lin_info <- function(tb, ents, lin) {
  i <- which(vapply(ents, function(e) lin %in% e, TRUE))
  if (length(i) != 1) stop("internal error: lineage ", lin, " is not tracked")
  j <- match(lin, ents[[i]]); d <- tb$dig[[i]]
  if (length(ents[[i]]) == 1) {
    list(i = i, j = 1L, single = TRUE, t = d, pend = rep(FALSE, length(d)), other = NULL, hidden = d)
  } else {
    pend <- d == 4L
    b <- if (j == 1L) d %% 2L else d %/% 2L
    o <- if (j == 1L) d %/% 2L else d %% 2L
    list(i = i, j = j, single = FALSE, t = ifelse(pend, 1L, b), pend = pend, other = ifelse(pend, 0L, o),
         hidden = ifelse(pend, 0L, b))
  }
}

# Finish an event: the entities `ents` (lineage ids) with the digits `digs` (one vector per entity, over the states of
# the old table `tb`), the weight vector w and the number of unobserved 0-species added dn0.  Entities without an event ahead
# (no lineage in ebound) are pooled.  Returns the new state vector, the new entities and the new table description.
bdr_finish <- function(tb, Q, w, ents, digs, dn0, ebound, nmax) {
  keep <- vapply(ents, function(l) any(ebound[l]), TRUE)
  da0 <- 0L; dq <- 0L; dL <- 0L
  for (i in which(!keep)) {
    d <- digs[[i]]
    if (length(ents[[i]]) == 1) { da0 <- da0 + (d == 0L); dL <- dL + 1L
    } else { da0 <- da0 + ifelse(d == 4L, 0L, (d %% 2L == 0L) + (d %/% 2L == 0L)); dq <- dq + (d == 4L); dL <- dL + 2L }
  }
  ents2 <- ents[keep]; digs2 <- digs[keep]
  rad2 <- vapply(ents2, function(e) if (length(e) == 1) 2L else 5L, 1L)
  L2 <- tb$L + dL
  dst <- bdr_dst(rad2, L2, nmax, digs2, tb$a0 + da0, tb$q + dq, tb$n0 + dn0, tb$n1, tb$d)
  val <- Q * w
  Q2 <- numeric(bdr_state_dim(rad2, L2, nmax))
  ok <- which(val > 0 & is.finite(val) & !is.na(dst))
  if (length(ok)) {
    s <- rowsum(val[ok], dst[ok], reorder = FALSE)
    ix <- as.integer(rownames(s))
    Q2[ix] <- Q2[ix] + as.numeric(s)
  }
  list(Q = Q2, ents = ents2, rad = rad2, L = L2)
}

# the number of states for the entities with radices rad
bdr_state_dim <- function(rad, L, nmax) {
  as.integer(bdr_nconf(rad) * bdr_pool_table(L)$n * bdr_npairs(nmax))
}

# the rate of a hybridization / introgression for the number of 1-species among the two parties (vector)
bdr_pair_rate <- function(s, r00, r01, r11) ifelse(s == 0L, r00, ifelse(s == 1L, r01, r11))

bdr_event <- function(ev, Q, ents, L, pars, nmax, ebound, dd_type = "population") {
  tb <- bdr_state_table(vapply(ents, function(e) if (length(e) == 1) 2L else 5L, 1L), L, nmax)
  r <- bdr_rates_vec(pars, if (dd_type == "species") tb$nsp0 + tb$nsp1 else tb$N, dd_type)   # N before the event
  digs <- tb$dig
  dn0 <- 0L
  if (ev$type == "D") {                                   # ---- subdivision node
    c0 <- ev$consumed
    inf <- bdr_lin_info(tb, ents, c0)
    w <- r$ls * (inf$t == 0L & !inf$pend)                  # the lineage must be a lone 0-species
    i <- inf$i
    if (inf$single) {
      ents2 <- ents[-i]; digs2 <- digs[-i]
    } else {                                              # the other lineage of the pair continues as a single lineage
      ents2 <- ents; digs2 <- digs
      ents2[[i]] <- setdiff(ents[[i]], c0); digs2[[i]] <- as.integer(inf$other)
    }
    ents2 <- c(ents2, list(ev$produced)); digs2 <- c(digs2, list(rep(4L, tb$d)))
    return(bdr_finish(tb, Q, w, ents2, digs2, dn0, ebound, nmax))
  }
  cons <- ev$consumed
  inf <- lapply(cons, function(x) bdr_lin_info(tb, ents, x))
  same <- inf[[1]]$i == inf[[2]]$i                          # both lineages belong to one pair
  s <- inf[[1]]$t + inf[[2]]$t
  valid <- rep(TRUE, tb$d)
  if (same) valid <- !inf[[1]]$pend                         # the two members of a pending pair are one species
  if (ev$type == "H") {                                    # ---- hybridization node
    w <- bdr_pair_rate(s, r$eh00, r$eh01, r$eh11) * (0.5)^s * valid
    ents2 <- ents; digs2 <- digs
    dn0 <- rep(0L, tb$d)
    drop <- integer(0)
    for (k in 1:2) {
      x <- inf[[k]]; dn0 <- dn0 + x$hidden             # the hidden partner of the parent continues as an unobserved 0-species
      if (x$single) { drop <- c(drop, x$i)
      } else if (!same) {                                   # the other lineage of the pair becomes a single lineage
        ents2[[x$i]] <- setdiff(ents2[[x$i]], cons[k]); digs2[[x$i]] <- as.integer(x$other)
      } else {
        drop <- c(drop, x$i)
      }
    }
    drop <- unique(drop)
    if (length(drop)) { ents2 <- ents2[-drop]; digs2 <- digs2[-drop] }
    ents2 <- c(ents2, list(ev$produced)); digs2 <- c(digs2, list(rep(0L, tb$d)))
    return(bdr_finish(tb, Q, w, ents2, digs2, dn0, ebound, nmax))
  }
  # ---- introgression node: the hosts go on as g1, g2
  w <- bdr_pair_rate(s, r$ei00, r$ei01, r$ei11) * (0.5)^s * valid
  ents2 <- ents
  for (k in 1:2) {
    i <- inf[[k]]$i; ents2[[i]][inf[[k]]$j] <- ev$produced[k]
  }
  bdr_finish(tb, Q, w, ents2, digs, dn0, ebound, nmax)
}
