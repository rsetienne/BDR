# bdr_events_direct.R
#
# The node transitions of the likelihood without vectors of the length of the state space in R (new in 1.0.2; used with
# rhs = "direct").  BDR_event() (bdr_events.R) builds, for every node, vectors with one element per STATE (d elements; d is
# in the millions for 20 tips).  Here R describes the node for every CODE of the tracked entities (NR elements, NR <= 2^max_tracked)
# and the C++ function BDR_event_apply() expands that description to the states.  The description of the node is the same
# logic as in BDR_event(); the tests compare the two.

# The codes of the tracked entities with radices rad: the digit of every entity, and the contribution of the entities to the
# numbers of observed 0-species (Zc), of 1-species with a hidden partner (Hpc) and of pending pairs (Qtc).
BDR_code_table <- function(rad) {
  m <- length(rad)
  NR <- as.integer(BDR_nconf(rad))
  stride <- if (m) c(1, cumprod(rad))[seq_len(m)] else numeric(0)
  code <- 0:(NR - 1L)
  dig <- lapply(seq_len(m), function(i) as.integer((code %/% stride[i]) %% rad[i]))
  Zc <- rep(0L, NR); Hpc <- rep(0L, NR); Qtc <- rep(0L, NR)
  for (i in seq_len(m)) {
    d <- dig[[i]]
    if (rad[i] == 2) {
      Zc <- Zc + (d == 0L); Hpc <- Hpc + (d == 1L)
    } else {
      b1 <- d %% 2L; b2 <- d %/% 2L; pend <- d == 4L
      Zc <- Zc + ifelse(pend, 0L, (b1 == 0L) + (b2 == 0L)); Hpc <- Hpc + ifelse(pend, 0L, b1 + b2); Qtc <- Qtc + pend
    }
  }
  list(NR = NR, stride = stride, dig = dig, Zc = as.integer(Zc), Hpc = as.integer(Hpc), Qtc = as.integer(Qtc))
}

# The node ev described for every code of the entities `ents` (see BDR_event() for the meaning of the cases).  Returns the
# new entities, and for every code: the kind of rate (1 subdivision; 2, 3, 4 hybridization of two 0-species, a 0- and a
# 1-species, two 1-species; 5, 6, 7 the same for introgression), the factor of the weight, the code after the event, the changes of
# the pooled composition (da0, dq) and of the number of unobserved 0-species (dn0).
BDR_event_codes <- function(ev, ents, ebound) {
  rad <- vapply(ents, function(e) if (length(e) == 1) 2L else 5L, 1L)
  ct <- BDR_code_table(rad); NR <- ct$NR
  tb <- list(dig = ct$dig)                                     # all that BDR_lin_info() reads
  digs <- ct$dig
  dn0 <- rep(0L, NR)
  if (ev$type == "D") {                                        # ---- subdivision node
    c0 <- ev$consumed
    inf <- BDR_lin_info(tb, ents, c0)
    kind <- rep(1L, NR)
    fac <- as.numeric(inf$t == 0L & !inf$pend)                 # the lineage must be a lone 0-species
    i <- inf$i
    if (inf$single) {
      ents2 <- ents[-i]; digs2 <- digs[-i]
    } else {
      ents2 <- ents; digs2 <- digs
      ents2[[i]] <- setdiff(ents[[i]], c0); digs2[[i]] <- as.integer(inf$other)
    }
    ents2 <- c(ents2, list(ev$produced)); digs2 <- c(digs2, list(rep(4L, NR)))
  } else {
    cons <- ev$consumed
    inf <- lapply(cons, function(x) BDR_lin_info(tb, ents, x))
    same <- inf[[1]]$i == inf[[2]]$i
    s <- inf[[1]]$t + inf[[2]]$t
    valid <- rep(TRUE, NR)
    if (same) valid <- !inf[[1]]$pend
    fac <- 0.5^s * valid
    if (ev$type == "H") {                                      # ---- hybridization node
      kind <- 2L + s
      ents2 <- ents; digs2 <- digs
      drop <- integer(0)
      for (k in 1:2) {
        x <- inf[[k]]; dn0 <- dn0 + x$hidden
        if (x$single) { drop <- c(drop, x$i)
        } else if (!same) {
          ents2[[x$i]] <- setdiff(ents2[[x$i]], cons[k]); digs2[[x$i]] <- as.integer(x$other)
        } else {
          drop <- c(drop, x$i)
        }
      }
      drop <- unique(drop)
      if (length(drop)) { ents2 <- ents2[-drop]; digs2 <- digs2[-drop] }
      ents2 <- c(ents2, list(ev$produced)); digs2 <- c(digs2, list(rep(0L, NR)))
    } else {                                                   # ---- introgression node
      kind <- 5L + s
      ents2 <- ents; digs2 <- digs
      for (k in 1:2) { i <- inf[[k]]$i; ents2[[i]][inf[[k]]$j] <- ev$produced[k] }
    }
  }
  # entities without an event ahead are pooled (as in BDR_finish())
  keep <- vapply(ents2, function(l) any(ebound[l]), TRUE)
  da0 <- rep(0L, NR); dq <- rep(0L, NR); dL <- 0L
  for (i in which(!keep)) {
    d <- digs2[[i]]
    if (length(ents2[[i]]) == 1) { da0 <- da0 + (d == 0L); dL <- dL + 1L
    } else { da0 <- da0 + ifelse(d == 4L, 0L, (d %% 2L == 0L) + (d %/% 2L == 0L)); dq <- dq + (d == 4L); dL <- dL + 2L }
  }
  ents3 <- ents2[keep]; digs3 <- digs2[keep]
  rad2 <- vapply(ents3, function(e) if (length(e) == 1) 2L else 5L, 1L)
  stride2 <- if (length(rad2)) c(1, cumprod(rad2))[seq_along(rad2)] else numeric(0)
  code2 <- rep(0, NR)
  for (i in seq_along(rad2)) code2 <- code2 + digs3[[i]] * stride2[i]
  list(ents = ents3, rad = rad2, dL = dL, NR = NR, NR2 = as.integer(BDR_nconf(rad2)), Zc = ct$Zc, Hpc = ct$Hpc, Qtc = ct$Qtc,
       kind = as.integer(kind), fac = as.numeric(fac), code2 = as.integer(code2), da0 = as.integer(da0), dq = as.integer(dq),
       dn0 = as.integer(dn0))
}

# The node step with the expansion in C++: the same as BDR_event(), same result.
BDR_event_direct <- function(ev, Q, ents, L, pars, nmax, ebound, dd_type = "population") {
  de <- BDR_event_codes(ev, ents, ebound)
  L2 <- L + de$dL
  Q2 <- BDR_event_apply(Q, de$NR, as.integer(L), as.integer(L2), de$NR2, as.integer(nmax), as.numeric(BDR_pars11(pars)),
                        dd_type == "species", de$Zc, de$Hpc, de$Qtc, de$kind, de$fac, de$code2, de$da0, de$dq, de$dn0)
  list(Q = Q2, ents = de$ents, rad = de$rad, L = L2)
}
