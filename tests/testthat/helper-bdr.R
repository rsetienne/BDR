# Helper functions shared by the tests of the BDR package.
# (testthat sources all files called helper-*.R before running the tests;
# the tests run inside the package namespace, so internal functions such as
# bdr_make_net() and bdr_sim_once() are available.)

bdr_test_pars2 <- function(nmax) c(nmax = nmax, cond = 0, verbose = 0)

# ---------------------------------------------------------------------------
# Reference: standard DDD Q-equations (dd_loglik2 with cond = 0, btorph = 1)
# for linear diversity-dependent speciation lambda(N) = max(0, la (1 - N/K))
# and constant extinction mu.  brts = crown age followed by the branching times.
# ---------------------------------------------------------------------------
ref_dd_loglik <- function(la, mu, K, brts, nmax) {
  brts <- sort(brts, decreasing = TRUE)
  tt <- c(-brts, 0); S <- length(tt)
  lam <- function(N) pmax(0, la * (1 - N / K))
  rhs <- function(t, x, k) {
    n <- 0:nmax; lx <- length(x); xx <- c(0, x, 0)
    list(lam(n - 1 + k) * (n + 2 * k - 1) * xx[1:lx] +
           mu * (n + 1) * xx[3:(lx + 2)] - (lam(n + k) + mu) * (n + k) * x)
  }
  x <- c(1, rep(0, nmax)); ll <- 0
  for (k in 2:S) {
    x <- deSolve::ode(x, c(tt[k - 1], tt[k]), rhs, k, method = "lsoda",
                      rtol = 1e-10, atol = 1e-14)[2, -1]
    if (k < S) x <- lam(0:nmax + k) * x
    s <- sum(x); ll <- ll + log(s); x <- x / s
  }
  unname(ll + log(x[1]))
}

# ---------------------------------------------------------------------------
# Network builders (class bdrnet) from a raw graph
# ---------------------------------------------------------------------------
make_test_net <- function(ages, types, edges, age, labels = NULL) {
  if (is.null(labels)) labels <- ifelse(types == "tip", paste0("t", seq_along(ages)), "")
  nodes <- data.frame(id = seq_along(ages), age = ages, type = types,
                      label = labels, stringsAsFactors = FALSE)
  bdr_make_net(list(nodes = nodes, edges = data.frame(from = edges[, 1], to = edges[, 2])),
               age, extant_only = FALSE)
}

# crown with two tips and nothing else
star_net <- function(age) {
  make_test_net(c(age, 0, 0), c("root", "tip", "tip"), rbind(c(1, 2), c(1, 3)), age)
}
# both crown lineages enter one hybridization node (two parallel branches of positive length: both parents
# are ghost parents), one tip (the hybrid)
parallel_net <- function(age, t) {
  make_test_net(c(age, t, 0), c("root", "hybridization", "tip"),
                rbind(c(1, 2), c(1, 2), c(2, 3)), age)
}
# the two crown lineages both continue and introgress at age tr: two attachment nodes (branches of length zero
# to the introgression node, which has no child), two tips
intro_pair_net <- function(age, tr) {
  make_test_net(c(age, tr, tr, tr, 0, 0), c("root", "attachment", "attachment", "introgression", "tip", "tip"),
                rbind(c(1, 2), c(1, 3), c(2, 5), c(2, 4), c(3, 6), c(3, 4)), age)
}
# the two crown lineages both continue and hybridize at age th: two attachment nodes and a hybrid tip
hyb_pair_net <- function(age, th) {
  make_test_net(c(age, th, th, th, 0, 0, 0), c("root", "attachment", "attachment", "hybridization", "tip", "tip", "tip"),
                rbind(c(1, 2), c(1, 3), c(2, 5), c(2, 4), c(3, 6), c(3, 4), c(4, 7)), age)
}
# crown lineage 1 continues (attachment at age t) and hybridizes with lineage 2, which is a ghost parent
# (a branch of positive length into the hybridization node); two tips
hyb_ghost_net <- function(age, t) {
  make_test_net(c(age, t, t, 0, 0), c("root", "attachment", "hybridization", "tip", "tip"),
                rbind(c(1, 2), c(1, 3), c(2, 4), c(2, 3), c(3, 5)), age)
}
# crown lineage 1 speciates at age t1 (daughters 1a and 1b); 1b and crown lineage 2 meet at age tr < t1 in an
# introgression (or a hybridization) between two attachments; three (or four) tips
three_lineage_net <- function(age, t1, tr, type = c("introgression", "hybridization")) {
  type <- match.arg(type)
  ages <- c(age, t1, tr, tr, tr, 0, 0, 0); types <- c("root", "speciation", "attachment", "attachment", type, "tip", "tip", "tip")
  edges <- rbind(c(1, 2), c(1, 4), c(2, 6), c(2, 3), c(3, 7), c(3, 5), c(4, 8), c(4, 5))
  if (type == "hybridization") { ages <- c(ages, 0); types <- c(types, "tip"); edges <- rbind(edges, c(5, 9)) }
  make_test_net(ages, types, edges, age)
}

# dense matrix exponential of G * t
expm_dense <- function(G, t) as.matrix(Matrix::expm(Matrix::Matrix(G * t)))

# ---------------------------------------------------------------------------
# Classification of simulated (unconditioned) outcomes into network classes
# ---------------------------------------------------------------------------
net_degrees <- function(net) {
  nn <- nrow(net$nodes)
  indeg <- tabulate(net$edges$to, nbins = nn); outdeg <- tabulate(net$edges$from, nbins = nn)
  list(n = nn, indeg = indeg, outdeg = outdeg, tip = outdeg == 0 & indeg == 1,
       hybrid = indeg >= 2 & outdeg >= 1, intro = indeg >= 2 & outdeg == 0)
}
is_star <- function(net) {
  d <- net_degrees(net)
  d$n == 3 && d$outdeg[net$root] == 2 && sum(d$tip) == 2
}
is_parallel <- function(net) {
  d <- net_degrees(net)
  d$n == 3 && d$outdeg[net$root] == 2 && sum(d$tip) == 1 && sum(d$hybrid) == 1
}
# the parents of the reticulation node of net, and whether all branches into it have length zero
retic_parents <- function(net) {
  d <- net_degrees(net); ed <- net$edges; v <- which(d$indeg == 2)
  list(v = v, par = ed$from[ed$to == v], len = ed$length[ed$to == v])
}
# root, two attachment nodes each with a tip and a branch of length zero into one introgression node
is_intro_pair <- function(net) {
  d <- net_degrees(net)
  if (d$n != 6 || sum(d$tip) != 2 || sum(d$intro) != 1 || d$outdeg[net$root] != 2) return(FALSE)
  r <- retic_parents(net)
  all(r$len < 1e-9) && !(net$root %in% r$par) && all(net$edges$from[match(r$par, net$edges$to)] == net$root)
}
# the same with a hybridization node and a hybrid tip
is_hyb_pair <- function(net) {
  d <- net_degrees(net)
  if (d$n != 7 || sum(d$tip) != 3 || sum(d$hybrid) != 1 || d$outdeg[net$root] != 2) return(FALSE)
  r <- retic_parents(net)
  all(r$len < 1e-9) && !(net$root %in% r$par) && all(net$edges$from[match(r$par, net$edges$to)] == net$root)
}
# one attachment node (a lineage that continues) and one ghost parent (a branch of positive length)
is_hyb_ghost <- function(net) {
  d <- net_degrees(net)
  if (d$n != 5 || sum(d$tip) != 2 || sum(d$hybrid) != 1 || d$outdeg[net$root] != 2) return(FALSE)
  r <- retic_parents(net)
  sum(r$len < 1e-9) == 1 && sum(r$len > 1e-9) == 1
}
# three lineages meet in the shape of three_lineage_net: lineage 1 speciated, and the reticulation joins one of
# its daughters with lineage 2
is_three_lineage <- function(net, type = c("introgression", "hybridization")) {
  type <- match.arg(type)
  d <- net_degrees(net); ed <- net$edges
  nret <- if (type == "introgression") sum(d$intro) else sum(d$hybrid)
  ntip <- if (type == "introgression") 3 else 4
  if (d$n != ntip + 5 || sum(d$tip) != ntip || nret != 1 || d$outdeg[net$root] != 2) return(FALSE)
  r <- retic_parents(net)
  if (!all(r$len < 1e-9) || net$root %in% r$par) return(FALSE)
  gp <- ed$from[match(r$par, ed$to)]
  sum(gp == net$root) == 1 && sum(gp != net$root) == 1
}

# frequency (and standard error) of a network class among UNCONDITIONED simulations
class_freq_sim <- function(classifier, pars, age, nsim, seed) {
  set.seed(seed)
  hit <- 0
  for (i in seq_len(nsim)) {
    g <- bdr_sim_once(pars, age, 2)
    if (is.null(g)) next
    if (classifier(bdr_make_net(g, age, extant_only = TRUE))) hit <- hit + 1
  }
  p <- hit / nsim
  list(p = p, se = sqrt(p * (1 - p) / nsim))
}

# ---------------------------------------------------------------------------
# Reference for the conditioning: DDD (dd_loglik, cond = 1 and 2) when there are no reticulations.
# Returns probsc[n + 1] = Q^soc_n(T) / ((n + 2)(n + 3)/6) (crown) or Q^1_n(T) / (n + 1) (stem), n = 0, 1, ...
# The probability of non-extinction is sum(probsc); the probability of survival and M species is probsc[M - soc + 1].
# ---------------------------------------------------------------------------
ref_dd_probsc <- function(la, mu, K, age, nmax, soc = 2) {
  lam <- function(N) pmax(0, la * (1 - N / K))
  rhs <- function(t, x, k) {
    n <- 0:nmax; lx <- length(x); xx <- c(0, x, 0)
    list(lam(n - 1 + k) * (n + 2 * k - 1) * xx[1:lx] + mu * (n + 1) * xx[3:(lx + 2)] - (lam(n + k) + mu) * (n + k) * x)
  }
  x <- deSolve::ode(c(1, rep(0, nmax)), c(0, age), rhs, soc, rtol = 1e-10, atol = 1e-14)[2, -1]
  aux <- if (soc == 2) (2:(nmax + 2)) * (3:(nmax + 3)) / 6 else 1:(nmax + 1)
  unname(x / aux)
}

# survival and number of extant species among UNCONDITIONED simulations
surv_sim <- function(pars, age, soc, nsim, seed) {
  set.seed(seed)
  surv <- 0; cnt <- integer(0)
  for (i in seq_len(nsim)) {
    g <- bdr_sim_once(pars, age, soc)
    if (is.null(g)) next
    net <- bdr_make_net(g, age, extant_only = TRUE)
    if (sum(net$edges$from == net$root) == soc) { surv <- surv + 1; cnt <- c(cnt, sum(net$nodes$type == "tip")) }
  }
  list(p = surv / nsim, cnt = cnt, nsim = nsim)
}

# ---------------------------------------------------------------------------
# Reference for the likelihood: the exact likelihood by tracking the type (0 or 1) of EVERY lineage (2^k states),
# written independently of the code of the package (no pooled lineages, no state with unobserved species).  It is
# valid in the regime mu = 0, K = Inf, in which every species is observed: no ghost parents and no hidden events,
# only subdivisions and the loss of subpopulations are hidden.  The events are the nodes of the network;
# between nodes a visible speciation, hybridization or introgression is impossible (it would be a node).
# ---------------------------------------------------------------------------
exact_types_loglik <- function(pars, net, root_state = "all0") {
  la <- pars[1]; ls <- pars[2]; mus <- pars[4]; eh <- pars[5]; ei <- pars[6]
  stopifnot(pars[3] == 0, is.infinite(pars[7]))
  prep <- bdr_net_prepare(net)
  ed <- net$edges; nd <- net$nodes
  zero <- nd$age[ed$from] - nd$age[ed$to] <= 1e-9
  in_e <- function(v) which(ed$to == v); out_e <- function(v) which(ed$from == v)
  cur <- out_e(net$root)                                   # the lineages: branches that cross the present time
  k <- length(cur)
  P <- numeric(2^k)
  if (root_state == "all0") P[1] <- 1 else for (s in 0:(2^k - 1)) P[s + 1] <- 1 / ((k + 1) * choose(k, sum(bitwAnd(bitwShiftR(s, 0:(k - 1)), 1L))))
  bits <- function(m, k) bitwAnd(bitwShiftR(m, 0:(k - 1)), 1L)
  gen <- function(k) {
    n <- 2^k; G <- matrix(0, n, n)
    for (s in seq_len(n)) {
      b <- bits(s - 1L, k); o <- sum(b); z <- k - o
      G[s, s] <- -(la * k + ls * z + mus * o + (eh + ei) * o * (o - 1) / 2)
      for (i in 0:(k - 1)) {
        flip <- bitwXor(s - 1L, bitwShiftL(1L, i))
        G[flip + 1, s] <- G[flip + 1, s] + (if (b[i + 1] == 0) ls else mus)
      }
    }
    G
  }
  set_zero <- function(P, i, k) {                          # sum over the type of lineage i, then set it to 0
    m <- 0:(2^k - 1); bi <- bitwShiftL(1L, i); Q <- numeric(2^k); lo <- m[bitwAnd(m, bi) == 0]
    Q[lo + 1] <- P[lo + 1] + P[bitwOr(lo, bi) + 1]
    Q
  }
  both_one_to_zero <- function(P, i, j, k) {               # both lineages are 1-species; afterwards both are 0-species
    m <- 0:(2^k - 1); bi <- bitwOr(bitwShiftL(1L, i), bitwShiftL(1L, j)); Q <- numeric(2^k); lo <- m[bitwAnd(m, bi) == 0]
    Q[lo + 1] <- P[bitwOr(lo, bi) + 1]
    Q
  }
  extend <- function(P) c(P, numeric(length(P)))           # a new lineage (the highest bit), a 0-species
  expm_apply <- function(G, t, P) as.numeric(as.matrix(Matrix::expm(Matrix::Matrix(G * t))) %*% P)
  ll <- 0; tprev <- prep$age
  for (ev in prep$events) {
    P <- expm_apply(gen(k), tprev - ev$age, P)
    v <- ev$node
    if (ev$type == "S") {
      pos <- match(in_e(v), cur); oe <- out_e(v)
      P <- la * extend(set_zero(P, pos - 1, k)); cur[pos] <- oe[1]; cur <- c(cur, oe[2]); k <- k + 1
    } else {
      ie <- in_e(v); stopifnot(all(zero[ie]), ev$type %in% c("HAA", "G"))
      host <- vapply(ie, function(e) in_e(ed$from[e]), 0L)    # the lineage of a host is the branch into its attachment node
      cont <- vapply(ie, function(e) { o <- out_e(ed$from[e]); o[!zero[o]] }, 0L)
      pA <- match(host[1], cur); pB <- match(host[2], cur)
      if (ev$type == "HAA") {
        P <- eh * extend(both_one_to_zero(P, pA - 1, pB - 1, k))
        cur[pA] <- cont[1]; cur[pB] <- cont[2]; cur <- c(cur, out_e(v)); k <- k + 1
      } else {
        P <- ei * both_one_to_zero(P, pA - 1, pB - 1, k)
        cur[pA] <- cont[1]; cur[pB] <- cont[2]
      }
    }
    s <- sum(P); if (s <= 0) return(-Inf)
    ll <- ll + log(s); P <- P / s; tprev <- ev$age
  }
  ll + log(sum(expm_apply(gen(k), tprev, P)))
}
